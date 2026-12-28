#!/usr/bin/env python3
"""Small regression tests of the high-incidence pressure comparison, without a CFD run."""
from pathlib import Path
import unittest
import xml.etree.ElementTree as ET

import m6_a606 as m6
import m6_pair

ROOT=Path(__file__).resolve().parents[1]


class HighIncidence(unittest.TestCase):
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
