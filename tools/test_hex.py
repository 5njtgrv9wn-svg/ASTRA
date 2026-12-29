"""Exact checks on trilinear hexahedra and projected wall triangles."""
from contextlib import redirect_stdout
import csv
import io
from itertools import product
from pathlib import Path
import struct
import tempfile
import unittest

if __package__:
    from . import hex_jacobian as jac
    from .crm_warp import projection
else:
    import hex_jacobian as jac
    from crm_warp import projection


def corners(f):
    return [f(i,j,k) for k,j,i in product(range(2),repeat=3)]


def sample(nodes,uvw):
    """Evaluate shape derivatives at uvw / 4. The determinant is scaled by 4**6."""
    rows = []
    for axis in range(3):
        weights = []
        for n in range(8):
            num = 1
            for k,x in enumerate(uvw):
                high = n >> k & 1
                if k == axis:
                    num *= 1 if high else -1
                else:
                    num *= x if high else 4-x
            weights.append(num)
        rows.append([sum(w*x for w,x in zip(weights,col)) for col in zip(*nodes)])
    (a,b,c),(d,e,f),(g,h,i) = rows
    return a*(e*i-f*h)+b*(f*g-d*i)+c*(d*h-e*g)


def table(name):
    with (Path(__file__).resolve().parents[1]/"docs/results"/(name+".csv")).open() as stream:
        return list(csv.DictReader(stream))


class Orientation(unittest.TestCase):
    def test_direct(self):
        nodes = [(0,0,0),(5,1,2),(-1,7,3),(6,7,1),
                 (0,-3,4),(6,2,8),(2,7,9),(9,6,7)]
        net = jac.determinant_net(nodes)
        for uvw in product(range(5),repeat=3):
            basis = [((4-t)**2,2*t*(4-t),t*t) for t in uvw]
            value = sum(net[i+3*j+9*k]*basis[0][i]*basis[1][j]*basis[2][k]
                        for i,j,k in product(range(3),repeat=3))
            self.assertEqual(value,8*sample(nodes,uvw))

    def test_dyadic(self):
        nodes = corners(lambda i,j,k: (2.**20+i*2.**-30, j*.25, k*.5))
        xyz,bits = jac.integers(iter(nodes))
        self.assertEqual(bits,30)
        self.assertEqual(jac.determinant_net(xyz),[8 << (3*bits-33)]*27)
        with self.assertRaises(ValueError):
            jac.integers([(0.,float("nan"),1.)])

    def test_twist(self):
        # det = 4(1-2w)^2+1. The middle coefficient is negative.
        net = jac.determinant_net(corners(lambda u,v,w: ((2-4*w)*u-v,u+(2-4*w)*v,w)))
        self.assertEqual(net,[40]*9+[-24]*9+[40]*9)
        self.assertEqual(jac.classify(net,0),("unresolved",0,None))
        self.assertEqual(jac.classify(net,3),("positive",1,8*64**3))

    def test_fold(self):
        # det = (1-3w)(2-3w) is positive at all corners but negative at the centre.
        net = jac.determinant_net(corners(lambda u,v,w: ((1-3*w)*u,(2-3*w)*v,w)))
        self.assertTrue(all(net[i]>0 for i in jac.CORNERS))
        self.assertEqual(jac.classify(net,3),("nonpositive",1,None))
        # A zero at w = 1/3 never becomes a corner in midpoint subdivision.
        net = jac.determinant_net(corners(lambda u,v,w: ((1-3*w)*u,(1-3*w)*v,w)))
        self.assertEqual(jac.classify(net,2),("unresolved",2,None))

    def test_scan(self):
        # Two blocks with very different length scales, one reversed layer.
        with tempfile.TemporaryDirectory() as root:
            path = Path(root)
            nmf = ["2","1 3 3 3","2 4 3 3"]
            with (path/"grid.x").open("wb") as f:
                f.write(struct.pack("<7i",2,3,3,3,4,3,3))
                for b,n in enumerate((3,4),1):
                    for side,axis in enumerate((2,2,0,0,1,1),1):
                        dims = n,3,3
                        nmf.append(f"WALL {b} {side} 1 {dims[(axis+1)%3]} 1 {dims[(axis+2)%3]}")
                    zs = (0.,.5,.75) if b==1 else (0.,2.,1.)
                    xyz = [(i+z/4,j,z) for z,j,i in product(zs,range(3),range(n))]
                    for values in zip(*xyz):
                        f.write(struct.pack(f"<{len(xyz)}d",*values))
            (path/"grid.nmf").write_text("\n".join(nmf)+"\n")
            with redirect_stdout(io.StringIO()):
                first,last = jac.check_grid("test",path,3,None)
            self.assertEqual([r["cells"] for r in (first,last)],[8,12])
            self.assertEqual([r["nonpositive"] for r in (first,last)],[0,6])
            self.assertEqual(last["first_nonpositive"],"1 1 2")
            self.assertEqual(first["min_bound_over_mean"],1.)
            # Split the second block across two tasks, then merge in file order.
            job = (path/"grid.x",28+24*27,2,(4,3,3))
            pieces = [jac.scan((*job,k,k+1,3)) for k in (0,1)]
            for key,value in jac.combine(pieces).items():
                self.assertEqual(last[key],value)

    def test_projection(self):
        a,b,c,d = (0,0,0),(2,8,0),(0,10,0),(10,10,0)
        self.assertEqual(projection((a,b,c,d)),(-1.,-1.5,.5,True,False))
        self.assertEqual(projection((b,d,a,c)),(-1.,.5,-1.5,False,True))
        self.assertEqual(projection((a,(10,0,0),c,d)),(1.,.5,.5,False,False))
        with self.assertRaises(ValueError):
            projection((a,b,b,c))

    def test_aircraft_tables(self):
        blocks = table("crm_hex")
        wall = table("crm_warp")
        names = {"coarse","medium","fine","display","low","high10"}
        self.assertEqual(len(blocks),108)
        self.assertEqual(len(wall),36)
        self.assertEqual(sum(int(r["cells"]) for r in blocks),30511480)
        self.assertEqual(sum(int(r["faces"]) for r in wall if r["region"]=="all"),369504)
        for name in names:
            data = [r for r in blocks if r["mesh"]==name]
            self.assertEqual([int(r["block"]) for r in data],list(range(1,19)))
            self.assertEqual(len({r["sha256"] for r in data}),1)
            for r in data:
                self.assertTrue(0<float(r["min_bound_over_mean"])<=1)
                self.assertTrue(all(r[key]=="0" for key in ("unresolved","nonpositive","subdivided")))
            all_faces,*parts = [r for r in wall if r["mesh"]==name]
            self.assertEqual(all_faces["region"],"all")
            self.assertEqual(len(parts),5)
            for key in ("faces","ad_flagged","bc_flagged","both_flagged"):
                self.assertEqual(int(all_faces[key]),sum(int(r[key]) for r in parts))
            self.assertEqual(int(all_faces["ad_flagged"]),int(name=="display"))
            self.assertEqual(all_faces["bc_flagged"],"0")
        face = next(r for r in wall if r["region"]=="all" and r["mesh"]=="display")
        self.assertEqual([face[k] for k in ("ordinal","block","i","j","k","side")],
                         ["147809","17","26","1","97","j-"])
        self.assertLess(float(face["ad_min_fraction"]),0.)
        self.assertGreater(float(face["bc_min_fraction"]),0.)
        for r in table("tail_mesh"):
            name = "coarse" if r["variant"]=="base" else r["variant"]
            self.assertEqual(r["mesh_sha256"],next(x["sha256"] for x in blocks if x["mesh"]==name))


if __name__ == "__main__":
    unittest.main()
