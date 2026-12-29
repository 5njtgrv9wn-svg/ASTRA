#!/usr/bin/env python3
"""Small regression tests of the high-incidence pressure comparison, without a CFD run."""
from pathlib import Path
import json
import tempfile
from types import SimpleNamespace
import unittest
import xml.etree.ElementTree as ET

import m6_a606 as m6
import m6_pair
import m6_iterations
import m6_trace

ROOT=Path(__file__).resolve().parents[1]


class HighIncidence(unittest.TestCase):
    def test_intervals(self):
        residuals = {"res_"+k:.001 for k in ("rho","mom","energy","k","omega")}
        h = [dict(residuals,iter=i,cl=.5,cd=.05) for i in range(1,2101)]
        h[1099]["cd"] += 6.e-5
        w = m6_iterations.windows(h)
        self.assertEqual([r["first"] for r in w],[101,1101])
        self.assertEqual([r["last"] for r in w],[1100,2100])
        self.assertEqual([r["forces_steady"] for r in w],[False,True])
        self.assertEqual(w[-1]["res_k_mean"],.001)
        self.assertRaises(ValueError,m6_iterations.windows,h[:999])
        h[6]["iter"] = 5
        self.assertRaises(ValueError,m6_iterations.windows,h)

    def test_trace(self):
        data = [dict(eta=e,side=s,x_c=x,observed=p,iter_1000=p+.05,iter_2000=p+.07,cp_range=.02)
                for (e,s),items in m6.targets(ROOT).items() for x,p in items]
        states = [dict(iteration=i,mesh="coarse",a1=.355,status=status,rms_cp=err,rms_to_last=gap)
                  for i,status,err,gap in [(1000,"running",.05,.02),(2000,"stalled",.07,0.)]]
        intervals = [dict(first=j+1,last=j+1000,cl_min=0,cl_max=.02,cl_range=.02,
                          cd_min=.04,cd_max=.04,cd_range=0.) for j in (0,1000)]
        plot = ET.fromstring(m6_trace.render(intervals,states,data))
        self.assertIn("Stalled","".join(plot.itertext()))
        data[0]["cp_range"] = .03
        self.assertRaises(ValueError,m6_trace.render,intervals,states,data)
        self.assertRaises(ValueError,m6_trace.render,intervals,states,data[:-1])

    def test_template(self):
        baseline=m6.read(ROOT/'cases/onera_m6.json')
        cfg=m6.case(ROOT)
        self.assertEqual(cfg['alpha_deg'],6.06)
        self.assertEqual(cfg['data_files'],[m6.SOURCE])
        self.assertEqual(cfg['sections_eta'][5],.96)
        self.assertEqual(baseline['alpha_deg'],3.06)
        self.assertEqual(cfg['turbulence'],baseline['turbulence'])

    def test_endpoint_and_span(self):
        curve=[(.02,1.),(.12,3.),(.26,-2.)]
        self.assertEqual(m6.linear(curve,.0),(1.,True))
        self.assertEqual(m6.linear(curve,.26),(-2.,False))
        self.assertAlmostEqual(m6.linear(curve,.07)[0],2.)
        self.assertEqual(m6.linear(curve,.12),(3.,False))
        self.assertEqual(m6.linear(curve,.8),(-2.,True))

    def test_recovery(self):
        # Main recovery is forward of the original search interval.
        profile=[(0,1.),(.03,-1.3),(.05,-.85),(.10,-.65),(.2,-.60),(.26,-.41),(.31,-.4)]
        result=m6.recovery(profile)
        self.assertEqual(result['left'],.03)
        self.assertAlmostEqual(result['slope'],22.5)
        self.assertEqual(result['restricted_left'],.2)
        self.assertEqual(result['second_left'],.2)
        self.assertTrue(0<result['second_slope_ratio']<.2)

    def test_chord_average(self):
        line=[(x,1+2*x) for x in [.01,.03,.04,.07,.2,.201,.32,.325]]
        self.assertAlmostEqual(m6.band_integral(line),1+.04+.30)
        with self.assertRaisesRegex(ValueError,'outside sampled'):
            m6.band_integral(line,0,.1)

    def test_convergence_reconstruction(self):
        keys=('rho','mom','energy','k','omega')
        h=[{'res_'+k:1 for k in keys}]+[{'res_'+k:.001 for k in keys} for _ in range(1000)]
        state=dict(status='converged',precision='single',residual_reference=dict.fromkeys(keys,1.),
                   residual=dict.fromkeys(keys,.001),residual_roundoff_estimate=dict.fromkeys(keys,.00011))
        checks=m6.residual_audit('coarse',state,h)
        self.assertTrue(all(r['passed'] and r['mean_ratio']==1 for r in checks))
        with self.assertRaisesRegex(ValueError,'fresh-start'):
            m6.residual_audit('coarse',state,h[1:])
        with self.assertRaisesRegex(ValueError,'convergence'):
            m6.residual_audit('coarse',dict(state,precision='double'),h)
        state['residual_roundoff_estimate']['k']=.00009
        with self.assertRaisesRegex(ValueError,'convergence for k'):
            m6.residual_audit('coarse',state,h)
        check=m6.residual_audit('coarse',dict(state,status='stalled'),h)
        self.assertFalse(check[3]['passed'])

    def test_inherited_residuals(self):
        keys = ("rho","mom","energy","k","omega")
        h = [{"res_"+k:1.e-5 for k in keys} for i in range(1000)]
        s = dict(status="converged",precision="double",residual_reference=dict.fromkeys(keys,.5),
                 residual=dict.fromkeys(keys,1.e-5),residual_roundoff_estimate=dict.fromkeys(keys,None))
        peaks = s["residual_reference"].copy()
        self.assertTrue(all(r["passed"] for r in m6.residual_audit("fine",s,h,peaks)))
        self.assertRaises(ValueError,m6.residual_audit,"fine",s,h,dict(peaks,mom=.2))
        h[5]["res_k"] = .75
        self.assertRaises(ValueError,m6.residual_audit,"fine",s,h,peaks)
        s["residual_reference"]["k"] = .75
        self.assertTrue(all(r["passed"] for r in m6.residual_audit("fine",s,h,peaks)))

    def test_restart_record(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            base,grid = root/"first",root/"grid"
            run = base/"runs"/"fine"
            for p in (run,base/"logs",grid,(root/m6.SOURCE).parent,root/"model/shapes"):
                p.mkdir(parents=True)
            for f in (root/m6.SOURCE,root/"model/shapes/onera_m6.bsp",base/(m6.NAME+".json"),
                      grid/"grid.x",grid/"grid.nmf",grid/"grid.json",run/"surface.csv",run/"forces.json",
                      run/"fields.json",run/"fields.bin",run/"sensor.bin"):
                f.write_bytes(b"sample")
            keys = ("rho","mom","energy","k","omega")
            state = dict(status="stalled",case=m6.NAME,cells=m6.CELLS["fine"],iterations=1,alpha_deg=6.06,
                         turbulence="SSTm",sst_a1=.355,flux="roe",limiter="van_albada",device="gpu",
                         qcr=False,precision="single",cfl=10,residual=dict.fromkeys(keys,1),
                         residual_reference=dict.fromkeys(keys,1),residual_roundoff_estimate=dict.fromkeys(keys,None))
            (run/"status.json").write_text(json.dumps(state))
            (run/"history.csv").write_text("iter,res_rho,res_mom,res_energy,res_k,res_omega,cl,cd,cm\n"
                                           "1,1,1,1,1,1,.5,.03,-.02\n")
            opts = SimpleNamespace(root=root,work=root/"next",continue_from=base,device="gpu",sst_a1=.355)
            info = dict(inputs=m6.input_hashes(root,base,grid),build={"solver/bin/cfd":"example"})
            receipt = dict(info,outputs=m6.output_hashes(run),returncode=3)
            (base/"logs/fine.json").write_text(json.dumps(receipt))
            self.assertEqual(m6.restart_record(opts,"fine",grid,info)["forces"]["cd"],.03)
            self.assertRaises(ValueError,m6.restart_record,opts,"fine",grid,dict(info,build={}))
            opts.sst_a1 = .31
            self.assertRaises(ValueError,m6.restart_record,opts,"fine",grid,info)
            opts.sst_a1 = .355
            (run/"fields.bin").write_bytes(b"different")
            self.assertRaises(ValueError,m6.restart_record,opts,"fine",grid,info)

    def test_measured(self):
        obs=m6.targets(ROOT)
        sections,taps=m6.compare('identity',obs,obs)
        self.assertEqual(len(taps),271)
        self.assertEqual(len(sections),7)
        self.assertEqual([s['rms_cp'] for s in sections],[0]*7)
        self.assertTrue(all(s['recovery_midpoint_shift']==0 for s in sections))
        outer=[v for v in taps if v['eta']>=.8 and v['side']=='upper' and .04<=v['x_c']<=.30]
        self.assertEqual(len(outer),29)
        last=sections[-1]
        self.assertGreater(last['exp_second_slope_ratio'],.95)
        self.assertGreater(last['exp_second_left'],last['exp_right'])

    def test_paired_effects(self):
        raw=m6.targets(ROOT)
        truth={(e,s,x):p for (e,s),line in raw.items() for x,p in line}
        def shifted(offset):
            return {k:p+(offset if m6_pair.outer(k) else 0) for k,p in truth.items()}
        fields={.31:dict(coarse=shifted(.3),medium=shifted(.1)),
                .355:dict(coarse=shifted(.2),medium=shifted(.25))}
        levels=['coarse','medium']
        effects=m6_pair.effects(fields,levels,truth)
        last=[e for e in effects if e['quantity']=='interaction_medium_minus_coarse']
        self.assertEqual([r['taps'] for r in last],[29,242,271])
        self.assertAlmostEqual(last[0]['mean'],.25)
        self.assertAlmostEqual(last[1]['rms'],0.)
        root=ET.fromstring(m6_pair.paired_figure(fields,levels,truth,False))
        self.assertIn('Includes unconverged runs',''.join(root.itertext()))


if __name__=='__main__':
    unittest.main()
