"""Test wall ordering and surface files independently on a synthetic PLOT3D box."""
import base64
import json
from pathlib import Path
import struct
import tempfile
import unittest

if __package__:
    from . import walls
else:
    import walls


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


if __name__ == "__main__":
    unittest.main()
