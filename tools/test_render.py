"""Exercise pressure normalization and geometry checks through the renderer CLI."""
import json
from pathlib import Path
import struct
import subprocess
import tempfile
import unittest


RENDER = Path(__file__).resolve().parents[1]/"solver/bin/render"


class RenderTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name)
        xyz = [(i,j,k) for k in range(3) for j in range(3) for i in range(3)]
        coords = [x for columns in zip(*xyz) for x in columns]
        (self.path/"grid.x").write_bytes(struct.pack("<4i81d",1,3,3,3,*coords))
        (self.path/"grid.nmf").write_text("1\n1 3 3 3\nWALL 1 2 1 3 1 3\n")
        self.file = self.path/"fields.bin"
        self.header = self.path/"fields.json"
        self.out = self.path/"out.png"
        self.fields(.5)

    def fields(self, speed, cp=.5, equations="compressible"):
        data = dict(type="float32",byte_order="little",
                    order="variable, block, k, j, i (i fastest); interior cells only",
                    variables=["rho","u","v","w","dp","k","omega","mut"],cells=8,
                    blocks=[dict(cells=[2,2,2],offset=0)],
                    units=dict(rho_inf=1,speed=speed,equations=equations,gamma=1.4,
                               p_inf=1/1.4 if equations=="compressible" else 0))
        self.header.write_text(json.dumps(data))
        vals = (1,speed,0,0,.5*speed*speed*cp,0,0,0)
        self.file.write_bytes(struct.pack("<64f",*(v for v in vals for _ in range(8))))

    def picture(self, *args, error=None):
        self.out.unlink(missing_ok=True)
        result = subprocess.run([RENDER,self.path,self.path,self.out,"size=120,100","half=1",
                                 "eye=1,1,6","at=1,1,1","up=0,1,0","fov=40",*args],
                                capture_output=True,text=True)
        if error:
            self.assertEqual(result.returncode,1,result.stderr)
            self.assertIn(error,result.stderr)
            self.assertFalse(self.out.exists())
            return
        self.assertEqual(result.returncode,0,result.stderr)
        self.output = result.stdout
        raw = self.out.read_bytes()
        self.assertTrue(raw.startswith(b"\x89PNG\r\n\x1a\n"))
        return raw

    def test_diagonal(self):
        self.picture()
        self.assertNotIn("alternate diagonal",self.output)
        # Move the centre of the top surface across a diagonal in one
        # quadrant. This artificial concave face only tests triangulation.
        grid = self.path/"grid.x"
        raw = bytearray(grid.read_bytes())
        for axis,value in enumerate((.2,1.8)):
            struct.pack_into("<d",raw,16+8*(axis*27+22),value)
        grid.write_bytes(raw)
        self.picture()
        self.assertIn("Wall faces drawn with alternate diagonal: 1\n",self.output)

    def test_pressure_scale(self):
        reference = self.picture()
        self.fields(.25)
        self.assertEqual(reference,self.picture())
        self.fields(1,equations="incompressible")
        self.assertEqual(reference,self.picture())
        self.picture("bubble=1",error="compressible solution")
        self.picture("cuts=1",error="compressible solution")
        self.fields(.5,cp=-.5)
        self.assertNotEqual(reference,self.picture())

    def test_grid_and_volume(self):
        expected = self.picture()
        nmf = self.path/"grid.nmf"
        nmf.write_text("1\n1 3 3 3\nWALL 1 2 3 1 3 1\n")
        self.assertEqual(self.picture(),expected)
        nmf.write_text("1\n1 3 3 3\nWALL 1 2 3 1 1 4\n")
        self.picture(error="wall outside grid")
        self.file.write_bytes(self.file.read_bytes()[:-1])
        self.picture(error="size mismatch")
        self.fields(.5)
        m = json.loads(self.header.read_text())
        m["blocks"][0]["cells"] = [2,4,1]
        self.header.write_text(json.dumps(m))
        self.picture(error="dimensions differ")
        self.fields(.5)
        m = json.loads(self.header.read_text())
        m["variables"].reverse()
        self.header.write_text(json.dumps(m))
        self.picture(error="field order")

    def test_view_parameters(self):
        self.picture("size=-1,100",error="image size")
        self.picture("size=1,1e18",error="image size")
        self.picture("range=1,1",error="colour range")
        self.picture("up=0,0,1",error="viewing direction")
        self.picture("fov=nan",error="invalid number")
        self.picture("color=speed",error="colour mode")


if __name__ == "__main__":
    unittest.main()
