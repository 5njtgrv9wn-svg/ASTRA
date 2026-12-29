"""Test wall ordering and surface files independently on a synthetic PLOT3D box."""
import base64
from contextlib import ExitStack
import csv
import json
import math
from pathlib import Path
import struct
import tempfile
import unittest

if __package__:
    from . import walls, wall_loads, crm_loads, crm_root, crm_spacing, crm_tail, crm_tail_plot
    from . import restart_fields
else:
    import walls, wall_loads, crm_loads, crm_root, crm_spacing, crm_tail, crm_tail_plot
    import restart_fields


class WallViewer(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        with (self.root/"grid.x").open("wb") as f:
            f.write(struct.pack("<4i",1,3,4,5))
            for axis in range(3):
                for k in range(5):
                    for j in range(4):
                        for i in range(3):
                            f.write(struct.pack("<d", (i,j,k)[axis]))
        lines = ["1", "1 3 4 5"]
        rows = ["wall_name,x,y,z,cp,cf,yplus"]
        names = []
        for side, n in enumerate((2,2,0,0,1,1),1):
            p, q = (n+1)%3, (n+2)%3
            # Opposite range directions. The writer traverses low indices first.
            lines.append(f"WALL 1 {side} {3+p} 1 1 {3+q}")
            names.append(f"side_{side}")
            for j in range(q+2):
                for i in range(p+2):
                    v = [0]*3
                    v[n] = 0 if side%2 else n+2
                    v[p],v[q] = i+.5,j+.5
                    rows.append(f"side_{side},{v[0]},{v[1]},{v[2]},{len(rows)},-.00001,.35")
        (self.root/"grid.nmf").write_text("\n".join(lines))
        (self.root/"surface.csv").write_text("\n".join(rows))
        self.rows = rows
        self.meta = {"case":"box","level":"coarse","wall_names":names, "pass":True}
        self.put("grid",self.meta)
        self.put("fields",dict(cells=24,blocks=[dict(cells=[2,3,4])]))
        self.put("status",dict(case="uniform",status="stalled",iterations=3,cells=24,blocks=1,
                               alpha_deg=0,turbulence="SSTm",sst_a1=.31,flux="roe",limiter="none",
                               precision="double",device="cpu",qcr=False))
        self.put("forces",dict(status="stalled",alpha_deg=0,total=dict(cl=.1,cd=.01,cm=.03)))

    def put(self,name,meta):
        (self.root/(name+".json")).write_text(json.dumps(meta))

    def test_all_sides(self):
        data = walls.extract(self.root,[self.root]*2)
        self.assertEqual(data["faces"],52)
        self.assertEqual([p["side"] for p in data["patches"]],["k−","k+","i−","i+","j−","j+"])
        self.assertEqual([p["cell"] for p in data["patches"]],
                         [(1,1,1),(1,1,4),(1,1,1),(2,1,1),(1,1,1),(1,3,1)])
        self.assertEqual(data["runs"][0],data["runs"][1])
        self.assertEqual(data["runs"][0]["status"],"stalled")
        v = struct.unpack("<156f",base64.b64decode(data["runs"][0]["values"]))
        self.assertEqual(list(v[::3]),list(range(1,53)))
        x = struct.unpack("<208f",base64.b64decode(data["samples"]))
        self.assertEqual(set(x[3::4]),{1.})
        self.assertEqual(x[:4],(.5,.5,0.,1.))

    def make_volume(self):
        self.put("fields",dict(type="float32",byte_order="little",
                 order="variable, block, k, j, i (i fastest); interior cells only",
                 variables=["rho","u","v","w","dp","k","omega","mut"],cells=24,
                 blocks=[dict(cells=[2,3,4],offset=0)],
                 units=dict(rho_inf=1,speed=.5,equations="compressible")))
        raw = struct.pack("<192f", *([0]*96+[i/8 for i in range(24)]+[0]*72))
        (self.root/"fields.bin").write_bytes(raw)

    def test_volume_order(self):
        self.make_volume()
        g = wall_loads.read_grid(self.root)
        def sample():
            with ExitStack() as stack:
                return list(wall_loads.volume_samples(self.root,g,dict(mach=.5),stack))
        # i + 2*j + 6*k in the interior. Each face is traversed in its own order.
        expected = [0,1,2,3,4,5, 18,19,20,21,22,23,
                    0,2,4,6,8,10,12,14,16,18,20,22, 1,3,5,7,9,11,13,15,17,19,21,23,
                    0,6,12,18,1,7,13,19, 4,10,16,22,5,11,17,23]
        self.assertEqual(sample(),expected)
        source = self.root/"fields.bin"
        raw = source.read_bytes()
        for damaged in (raw[:-1],raw+b"0",raw[:384]+struct.pack("<f",math.nan)+raw[388:]):
            source.write_bytes(damaged)
            self.assertRaises(ValueError,sample)
        source.write_bytes(raw)
        data = walls.read(self.root,"fields.json")
        for change in (dict(byte_order="big"),dict(blocks=[dict(cells=[2,3,4],offset=1)]),
                       dict(units=dict(rho_inf=1,speed=.6,equations="compressible"))):
            self.put("fields",dict(data,**change))
            self.assertRaises(ValueError,sample)

    def test_volume_at_opposite_walls(self):
        # Uniform Cp gives no net force. A wrong pressure in fields.bin must
        # fail the affected wall checks even if every force remains identical.
        self.make_volume()
        raw = struct.pack("<192f", *([0]*96+[.125]*24+[0]*72))
        (self.root/"fields.bin").write_bytes(raw)
        state = walls.read(self.root,"status.json")
        self.put("status",dict(state,status="converged"))
        self.put("forces",dict(status="converged",alpha_deg=0,total=dict.fromkeys(wall_loads.COEFFICIENTS,0),
                 walls={name:dict.fromkeys(wall_loads.COEFFICIENTS,0) for name in self.meta["wall_names"]}))
        # alpha=0, so only i faces exert pressure drag, with opposite signs.
        forces = walls.read(self.root,"forces.json")
        for side, drag in (("side_3",-1),("side_4",1)):
            forces["walls"][side].update(cd_pressure=drag,cd=drag)
        self.put("forces",forces)
        rows = [self.rows[0]]+[",".join(row.split(",")[:4]+["1","0","0"]) for row in self.rows[1:]]
        (self.root/"surface.csv").write_text("\n".join(rows))
        case = dict(name="uniform",mach=.5,reference=dict(area=12))
        def audit():
            return wall_loads.audit(self.root,case,[self.root],check_volume=True)
        self.assertTrue(all(row["passed"] and row["cp_max_abs"]==0 for row in audit()))
        (self.root/"fields.bin").write_bytes(raw[:384]+struct.pack("<f",.25)+raw[388:])
        self.assertEqual([r["wall"] for r in audit() if not r["passed"]],["side_1","side_3","side_5","total"])

    def test_volume_subpatches_across_blocks(self):
        self.make_volume()
        g = wall_loads.read_grid(self.root)
        g.cells.append((3,2,3))
        # Partial j+ and k- patches in reverse block order.
        g.walls = [(1,[(1,3),(1,3),(1,3)]),(0,[(0,2),(1,2),(-1,1)])]
        data = walls.read(self.root,"fields.json")
        data["blocks"].append(dict(cells=[3,2,3],offset=24))
        data["cells"] = 42
        data["units"].update(equations="incompressible",speed=1)
        self.put("fields",data)
        raw = struct.pack("<336f",*([0]*168+[i/2 for i in range(42)]+[0]*126))
        (self.root/"fields.bin").write_bytes(raw)
        with ExitStack() as stack:
            cp = list(wall_loads.volume_samples(self.root,g,dict(mach=.15),stack))
        self.assertEqual(cp,[34,40,35,41,2,3])

    def test_pressure_forces(self):
        # A 2 by 3 by 4 box. Opposite wall pairs differ in Cp by one.
        status = walls.read(self.root,"status.json")
        status.update(status="converged",alpha_deg=30)
        self.put("status",status)
        source = dict(name="uniform",reference=dict(area=12))
        lines = [self.rows[0]]
        for r in self.rows[1:]:
            fields = r.split(",")
            fields[4] = fields[0].split("_")[1]
            lines.append(",".join(fields))
        surface = self.root/"surface.csv"
        surface.write_text("\n".join(lines)+"\n")
        ca,sa = math.cos(math.pi/6),.5
        loads = {}
        for i,(fx,fz) in enumerate([(0,-.5),(0,1),(-3,0),(4,0),(0,0),(0,0)],1):
            cd = ca*fx+sa*fz
            loads[f"side_{i}"] = dict(cd=cd,cd_pressure=cd,cd_friction=0,cm=0,cl=ca*fz-sa*fx,cy=0)
        total = {k:sum(v[k] for v in loads.values()) for k in loads["side_1"]}
        self.put("forces",dict(status="converged",alpha_deg=30,total=total,walls=loads))
        results = wall_loads.audit(self.root,source,[self.root])
        self.assertEqual(len(results),7)
        self.assertTrue(all(r["passed"] for r in results))
        self.assertAlmostEqual(results[-1]["cd_from_cp"],ca+.5*sa)
        self.assertAlmostEqual(results[-1]["cl_from_cp"],.5*ca-sa)
        self.assertEqual(results[-1]["area"],52)
        self.assertEqual(results[-1]["cf_negative"],1)
        # Detect a wrong reference area and a changed Cp without relying
        # on the consistency of the original force output by itself.
        other = dict(source,reference=dict(area=24))
        self.assertFalse(wall_loads.audit(self.root,other,[self.root])[-1]["passed"])
        surface.write_text(surface.read_text().replace(",3,-.00001",",4,-.00001"))
        self.assertFalse(wall_loads.audit(self.root,source,[self.root])[-1]["passed"])
        loads["side_1"]["cd"] += .01
        self.put("forces",dict(status="converged",alpha_deg=30,total=total,walls=loads))
        self.assertRaises(ValueError,wall_loads.audit,self.root,source,[self.root])

    def test_area_statistics(self):
        sample=wall_loads.Sample
        s=wall_loads.statistics([sample(3,3,-1,0,0),sample(1,90,1,0,0),sample(2,7,1,0,0)])
        self.assertEqual((s["yplus_p50"],s["yplus_p95"],s["yplus_max"]),(1,2,3))
        self.assertEqual((s["yplus_above_1"],s["yplus_above_2"],s["cf_negative"]),(.1,.03,.03))
        quad = [(0,0,0),(1,0,0),(0,1,0),(1,1,.2)]
        inner = [(x,y,z+1) for x,y,z in quad]
        _,v,a = wall_loads.geometry(quad,inner,"k−")
        self.assertEqual(v,(.1,.1,-1))
        self.assertAlmostEqual(a,math.sqrt(1.02))
        self.assertRaises(ValueError,wall_loads.geometry,quad,inner,"k+")

    def test_mesh_only_and_untrusted_labels(self):
        self.meta["case"] = "</script><script>test</script>"
        self.put("grid",self.meta)
        data = walls.extract(self.root,[],True)
        self.assertEqual(data["runs"],[])
        target = self.root/"test.html"
        walls.render(data,target)
        text = target.read_text()
        self.assertNotIn(self.meta["case"],text)
        self.assertNotIn("__WALL_DATA__",text)
        self.assertIn(r"\u003c/script>",text)
        self.assertRaises(FileExistsError,walls.render,data,target)

    def test_corrupt_archives(self):
        rows = self.rows
        for change in [rows[:-1], rows+[rows[-1]], [rows[0],rows[2],rows[1]]+rows[3:],
                       rows[:-1]+[rows[-1].replace(".35","-1")],
                       rows[:-1]+[rows[-1].replace("-.00001","nan")],
                       rows[:-1]+[rows[-1].replace("side_6","side_3")]]:
            (self.root/"surface.csv").write_text("\n".join(change))
            self.assertRaises(ValueError,walls.extract,self.root,[self.root])

    def test_mismatch(self):
        self.put("fields",dict(cells=24,blocks=[dict(cells=[3,2,4])]))
        self.assertRaises(ValueError,walls.extract,self.root,[self.root])
        self.meta["pass"] = False
        self.put("grid",self.meta)
        self.assertRaises(ValueError,walls.extract,self.root,[])


class WallSpacing(unittest.TestCase):
    def test_offset_layer(self):
        w = [(0,0,0),(3,0,0),(0,2,0),(3,2,0)]
        q = [(x+1,y,z+1) for x,y,z in w]
        self.assertEqual(crm_spacing.layer(w,q),(6,1,45,0,0))
        self.assertRaises(ValueError,crm_spacing.layer,q,w)
        self.assertRaises(ValueError,crm_spacing.layer,w,w)
        # Warp the outer face to rule out a parallelepiped-only formula.
        q[3] = (4.5,2.1,1.4)
        area,h,tilt,err,rounded = crm_spacing.layer(w,q)
        self.assertEqual(area,6)
        self.assertAlmostEqual(h,1.1)
        self.assertGreater(tilt,45)
        self.assertLess(err,1.e-15)
        self.assertTrue(0 < rounded < 1.e-7)

    def test_local_chord_and_turn(self):
        # Sweep and taper change x at each station.
        w = [(y+(2-y)*x,y,0) for x in (1,0,.25,1) for y in (0,1)]
        self.assertEqual(crm_spacing.chord(w,1,3),[1,1,0,0,.25,.25,1,1])
        self.assertRaises(ValueError,crm_spacing.chord,[(0,1,2)]*8,1,3)
        arc = [(x,y,z) for z in (0,1) for x,y in ((0,0),(1,0),(1,1))]
        self.assertEqual(list(crm_spacing.turns(arc,2,1)),[0,90,0]*2)

    def test_wall_area(self):
        low = crm_spacing.Sample(2,.9,3,0,0,2,.95,(1,2,3,4))
        high = crm_spacing.Sample(3,1.2,4,0,1.e-8,40,1.4,(1,2,3,5))
        row = crm_spacing.summary("fine","all",[low,high],1.)
        self.assertEqual((row["faces"],row["area"]),(2,5))
        self.assertEqual(row["turn_p95"],40)
        self.assertEqual(row["yplus_above_1_area_fraction"],.6)
        self.assertEqual(row["outside_band_area_fraction"],.6)
        self.assertEqual(row["turn_max_cell"],"1 2 3 5")


class RestartFields(unittest.TestCase):
    def test_frozen_state(self):
        with tempfile.TemporaryDirectory() as folder:
            ref,other = (Path(folder)/name for name in ("base","replay"))
            one = 0x3f800000
            state = struct.pack("<21f",*range(21))
            ref.write_bytes(state+struct.pack("<3I",one,one,0))
            other.write_bytes(state+struct.pack("<3I",one,one+2,1))
            r = restart_fields.compare(ref,other,3)
            self.assertEqual(r["mut_step_counts"],"0=1 1=1 2=1")
            self.assertEqual(r["primary_values_matched"],21)
            self.assertEqual(r["mut_changed"],2)
            self.assertEqual(r["mut_max_steps"],2)
            self.assertEqual(r["mut_max_relative"],1)
            self.assertEqual(r["mut_max_abs"],2**-22)
            self.assertNotEqual(r["reference_sha256"],r["replay_sha256"])
            self.assertEqual(restart_fields.compare(ref,ref,3)["mut_changed"],0)
            for corrupt in (ref.read_bytes()[:-1],ref.read_bytes()+b"x",
                            b"9"+ref.read_bytes()[1:],state+struct.pack("<3f",1,1,-1),
                            state+struct.pack("<3f",1,1,float("nan"))):
                other.write_bytes(corrupt)
                self.assertRaises(ValueError,restart_fields.compare,ref,other,3)


class TailSpacing(unittest.TestCase):
    def test_archived_tail(self):
        def table(stem):
            with (crm_loads.ROOT/f"docs/results/tail_{stem}.csv").open(newline="") as f:
                return list(csv.DictReader(f))
        meshes,flows,samples = map(table,("mesh","flow","pressure"))
        keys = ["base","low","high10"]
        self.assertEqual([r["variant"] for r in flows],keys)
        self.assertEqual([r["variant"] for r in meshes],keys)
        self.assertEqual(len({r["mesh_sha256"] for r in meshes}),3)
        for m,f in zip(meshes,flows):
            self.assertEqual(float(m["rim0"]),crm_tail.SETTINGS[m["variant"]])
            self.assertEqual(m["rim0"],f["rim0"])
            self.assertEqual(int(m["tail_wall_moved"]),0 if m["variant"]=="base" else 2225)
            self.assertEqual(int(m["other_wall_moved"])+int(m["fuselage_wall_moved"]),0)
            self.assertEqual(f["status"],"converged")
            self.assertLess(abs(float(f["cl"])-.5),.001)
            self.assertLess(float(f["cl_range"]),.001)
            self.assertLess(float(f["cd_range"]),5.e-5)
            self.assertAlmostEqual(float(f["cd_range"]),float(f["cd_max"])-float(f["cd_min"]))
            self.assertAlmostEqual(float(f["cd"]),float(f["cdp"])+float(f["cdf"]))
            self.assertLess(float(f["pressure_drag_gap"]),wall_loads.PRESSURE_TOL)
            for name in ("cd","cdp","cdf","body_cd","tail_cd","tail_tip_cd"):
                self.assertAlmostEqual(float(f[name+"_counts_vs_base"]),
                                       1.e4*(float(f[name])-float(flows[0][name])))
        self.assertEqual(len(samples),14)
        components = table("balance")
        self.assertEqual(len(components),12)
        for f in flows:
            rows = {r["region"]:r for r in components if r["variant"]==f["variant"]}
            self.assertEqual(set(rows),{"wing","tail","fuselage","total"})
            for k in ("cl","cd","cm","cd_pressure","cd_friction","cm_pressure","cm_remainder"):
                self.assertAlmostEqual(sum(float(rows[part][k]) for part in ("wing","tail","fuselage")),
                                       float(rows["total"][k]),places=8)
            for k in ("cd","cm"):
                self.assertLessEqual(float(f[k+"_min"]),float(f[k+"_mean"]))
                self.assertLessEqual(float(f[k+"_mean"]),float(f[k+"_max"]))
                self.assertEqual(rows["total"][k],f[k])
        for key in keys[1:]:
            groups = {r["region"]:r for r in samples if r["variant"]==key}
            self.assertEqual(set(groups),{"all","aft_body","wing","wing_tip","tail","tail_tip","fuselage"})
            for name,r in groups.items():
                self.assertEqual(sum(int(r[k]) for k in ("fixed_faces","moved_wall","moved_interior_only")),
                                 int(r["faces"]))
                self.assertLessEqual(abs(float(r["cp_bias"])),float(r["cp_rms"]))
                self.assertLessEqual(float(r["cp_rms"]),float(r["cp_max_abs"]))
                if name in ("wing","wing_tip"):
                    self.assertEqual(float(r["fixed_area_fraction"]),1.)
            self.assertEqual(int(groups["all"]["fixed_faces"]),
                             sum(int(r["fixed_faces"]) for k,r in groups.items()
                                 if k not in ("all","aft_body")))

    def test_drag_axis(self):
        for lo,hi in ((0,0),(-.050001,.111),(-2.,15.),(-.00032,.00035)):
            ticks = crm_tail_plot.scale({"base":(lo,hi,0)})
            self.assertIn(0,ticks)
            self.assertLessEqual(ticks[0],lo)
            self.assertGreaterEqual(ticks[-1],hi)
            self.assertLess(ticks[0],ticks[-1])
            self.assertEqual(ticks,sorted(set(ticks)))

    def test_pressure_matching(self):
        wall = [(0,0,0),(1,0,0),(0,2,0),(1,2,0)]
        outer = [(x,y,1) for x,y,_ in wall]
        def compare(a,b):
            return crm_tail.match_cell((wall,outer),(a,b),range(4),.25,(17,8,1,9))
        fixed = compare(wall,outer)
        self.assertEqual(fixed,crm_tail.Match(2.,False,.25,(17,8,1,9)))
        moved_in = compare(wall,[(1e-16,0,1),*outer[1:]])
        moved_wall = compare([*wall[:3],(1.01,2,0)],outer)
        self.assertIsNone(moved_in.difference)
        self.assertFalse(moved_in.wall_moved)
        self.assertIsNone(moved_wall.difference)
        self.assertTrue(moved_wall.wall_moved)
        second = crm_tail.Match(6.,False,-.5,(17,9,1,9))
        r = crm_tail.pressure_statistics("low","tail",[fixed,second,moved_in,moved_wall])
        self.assertEqual((r["moved_wall"],r["moved_interior_only"],r["fixed_faces"]),(1,1,2))
        self.assertAlmostEqual(r["fixed_area_fraction"],2/3)
        self.assertAlmostEqual(r["cp_bias"],-.3125)
        self.assertAlmostEqual(r["cp_rms"],(1.625/8)**.5)
        self.assertEqual((r["cp_max_abs"],r["cp_max_cell"]),(.5,"17 9 1 9"))
        empty = crm_tail.pressure_statistics("low","tail",[moved_in,moved_wall])
        self.assertEqual(empty["fixed_area_fraction"],0)
        self.assertIsNone(empty["cp_rms"])
        self.assertIsNone(empty["cp_max_cell"])

    def test_patch_motion(self):
        def patches(v):
            body = [(0,0,0),(0,1,0),(1,0,0),(1,1,0)]
            tail = [*body[:3],(1,1,v)]
            return [(16,name,(data,None,(1,1),"j−")) for name,data in
                    (("tail",tail),("fuselage",body),("tail_tip",body))]
        r = crm_tail.wall_movement(patches(0),patches(.2))
        self.assertEqual((r["tail_wall_nodes"],r["tail_wall_moved"]),(4,1))
        self.assertAlmostEqual(r["tail_wall_max_motion"],.2)
        self.assertEqual(r["fuselage_wall_moved"]+r["other_wall_moved"],0)
        self.assertRaises(ValueError,crm_tail.wall_movement,patches(0),patches(1)[::-1])

    def test_node_displacement(self):
        dims = [(1,1,1),(1,1,2)]
        with tempfile.TemporaryDirectory() as tmp:
            a,b = Path(tmp)/"base",Path(tmp)/"trial"
            header = struct.pack("<7i",2,2,2,2,2,2,3)
            data = [0.] * 60
            a.write_bytes(header + struct.pack("<60d",*data))
            self.assertEqual(crm_tail.movement(a,a,dims),("",0,0))
            data[24+1],data[24+1+12],data[24+10+24] = 3,4,1
            b.write_bytes(header + struct.pack("<60d",*data))
            self.assertEqual(crm_tail.movement(a,b,dims),("2",2,5))
            b.write_bytes(b.read_bytes()[:-1])
            self.assertRaises(ValueError,crm_tail.movement,a,b,dims)

    def test_two_sides_of_rim(self):
        def section(left,right):
            return ([(x,t,0) for x,l,r in zip([1,.05,0,.25],left,right) for t in (l,r)],
                    None,(1,3),"j−")
        common = [0]*4
        tail = section([-1,-1,-2,-1],common)
        cap = section(common,[8,4,1,5])
        self.assertEqual(crm_tail.rim(tail,cap),(2,2,4))
        cap[0][0] = (1,.01,0)
        self.assertRaises(ValueError,crm_tail.rim,tail,cap)

    def test_fixed_lift_history(self):
        ref = {k:1. for k in ("rho","mom","energy","k","omega")}
        last = {k:1e-5 for k in ref}
        status = dict(status="converged",case="crm_wbt",device="gpu",precision="single",
                      equations="compressible",flux="roe",turbulence="SSTm",sst_a1=.355,
                      limiter="van_albada",iterations=1001,residual_reference=ref,
                      residual=last,residual_roundoff_estimate={k:1e-8 for k in ref})
        total = dict(cl=.5,cd=.03,cm=-.05)
        history = [dict(total,iter=i,**{"res_"+k:v for k,v in (ref if i==1 else last).items()})
                   for i in range(1,1002)]
        history[0]["cl"] = 0.
        self.assertEqual(crm_tail.convergence(status,total,history),(0.,0.))
        self.assertRaises(ValueError,crm_tail.convergence,dict(status,sst_a1=.31),total,history)
        history[1]["cd"] += 6e-5
        self.assertRaises(ValueError,crm_tail.convergence,status,total,history)
        history[1]["cd"] = .03
        history[1]["res_k"] = float("nan")
        self.assertRaises(ValueError,crm_tail.convergence,status,total,history)


class AircraftLoads(unittest.TestCase):
    def test_corner_masks(self):
        # Strip widths at x=.9 and .6 differ. Reversal beyond the first gap
        # belongs to a separate patch and must be excluded.
        x = [1.,.9,.6,.25,0.,.5]
        row = [(-1,-1,.2),(-1,0,.1),(0,1,.4),(-1,-1,.3)]
        self.assertEqual(crm_root.prefix(row,0),2)
        self.assertEqual(crm_root.prefix(row,1),1)
        sides = ("wing","fuselage")
        stations = {1:row,2:[(-1,-1,.3)]}
        nodes = {i:[(v,0,0) for v in (0,.3,.7,1.,1.5)] for i in stations}
        record = crm_root.measure(x, {side:stations for side in sides}, {side:nodes for side in sides})
        self.assertEqual(record["stations"],2)
        self.assertAlmostEqual(record["both_u"],1.2)
        self.assertAlmostEqual(record["both_cf"],1.)
        self.assertAlmostEqual(record["both_disagree"],.2)
        self.assertAlmostEqual(record["both_strip"],.3)

    def test_archived_root(self):
        with (crm_loads.ROOT/"docs/results/crm_root.csv").open() as f:
            records = list(csv.DictReader(f))
        self.assertEqual(len(records),9)
        for r in records:
            for field in ("strip","u","cf","disagree"):
                self.assertAlmostEqual(float(r["wing_"+field])+float(r["fuselage_"+field]),float(r["both_"+field]))
            gap = abs(float(r["both_u"])-float(r["both_cf"]))
            self.assertLessEqual(gap,float(r["both_disagree"])+1.e-15)
        display = {r["run"]:r for r in records if r["level"]=="display"}
        for name, value in (("sst355_roe_albada",.081),("sa_roe_weno",.182),("sa_qcr_roe_weno",.075)):
            self.assertAlmostEqual(float(display[name]["both_strip"])*100,value,places=3)

    def test_rotation(self):
        first = dict(cd_from_cp=.1,cl_from_cp=.5,alpha_deg=0)
        rotated = dict(cd_from_cp=.5,cl_from_cp=-.1,alpha_deg=90)
        changed = dict(cd_from_cp=.2,cl_from_cp=.4,alpha_deg=0)
        force,turn=crm_loads.decompose(first,rotated)
        self.assertAlmostEqual(force,0.)
        self.assertAlmostEqual(turn,.4)
        force,turn=crm_loads.decompose(first,changed)
        self.assertAlmostEqual(force,.1)
        self.assertAlmostEqual(turn,0.)

    def test_published_outputs(self):
        saved=crm_loads.ROOT/"docs/results"
        with (saved/"crm_wall_loads.csv").open() as f:
            rows=list(csv.DictReader(f))
        series=crm_loads.inputs(rows)
        delta=crm_loads.changes(series)
        self.assertEqual(sum(int(r['faces']) for r in rows if r['wall']=='total'),747344)
        self.assertLess(max(float(r['cp_max_abs']) for r in rows),5e-7)
        self.assertRaises(ValueError,crm_loads.inputs,[dict(rows[0],cp_max_scaled=1e-5)]+rows[1:])
        self.assertAlmostEqual(delta[-1]['net_counts'],-17.8341072,places=6)
        with tempfile.TemporaryDirectory() as tmp:
            target=Path(tmp)/'comparison.csv'
            wall_loads.save(target,delta)
            with target.open() as stream, (saved/'crm_drag_changes.csv').open() as reference:
                actual=list(csv.DictReader(stream))
                expected=list(csv.DictReader(reference))
            self.assertEqual(len(actual),len(expected))
            for r,s in zip(actual,expected):
                self.assertEqual(r.keys(),s.keys())
                self.assertEqual(r["component"],s["component"])
                for key in r.keys()-{"component"}:
                    self.assertAlmostEqual(float(r[key]),float(s[key]),places=9)
        self.assertEqual(crm_loads.figure(series,delta),(saved/'crm_drag.svg').read_text())
        self.assertRaises(ValueError,crm_loads.inputs,rows[:-1])
        self.assertRaises(ValueError,crm_loads.inputs,rows[1:]+[rows[-1]])
        rows[0]['cd_from_cp']='0.1'
        self.assertRaises(ValueError,crm_loads.inputs,rows)


if __name__ == "__main__":
    unittest.main()
