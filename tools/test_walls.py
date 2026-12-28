"""Test wall ordering and surface files independently on a synthetic PLOT3D box."""
import base64
import csv
import json
import math
from pathlib import Path
import struct
import tempfile
import unittest

if __package__:
    from . import walls, wall_loads, crm_loads
else:
    import walls, wall_loads, crm_loads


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
        self.assertEqual(data["runs"][0],data["runs"][1])
        self.assertEqual(data["runs"][0]["status"],"stalled")
        v = struct.unpack("<156f",base64.b64decode(data["runs"][0]["values"]))
        self.assertEqual(list(v[::3]),list(range(1,53)))
        x = struct.unpack("<208f",base64.b64decode(data["samples"]))
        self.assertEqual(set(x[3::4]),{1.})
        self.assertEqual(x[:4],(.5,.5,0.,1.))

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
        s=wall_loads.statistics([(3,3,-1,0,0),(1,90,1,0,0),(2,7,1,0,0)])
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


class AircraftLoads(unittest.TestCase):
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
