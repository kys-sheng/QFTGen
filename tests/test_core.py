import unittest
from itertools import combinations
from pathlib import Path
import tempfile
import sympy as s

from qftgen import Model, algebra, solve, report
from qftgen.__main__ import build
from qftgen.spinors import C, PL, EPS

ROOT = Path(__file__).resolve().parents[1]


def example(name):
    return Model.load(ROOT/"examples"/(name+".yaml"))


def single(kind,n,field="complex_scalar",rep="fundamental"):
    return Model(dict(gauge_groups=[dict(name="G",group=kind,N=n)],
                      fields=[dict(name="a",type=field,representations={"G":rep})]))


class Tests(unittest.TestCase):
    def test_algebra(self):
        for kind,n,d in [("SU",3,8),("SO",5,10),("USp",4,10),("G2",0,14)]:
            with self.subTest(kind=kind):
                t,ad = algebra(kind,n)
                self.assertEqual(len(t),d)
                for i,a in enumerate(t):
                    self.assertEqual(a.H,-a)
                    self.assertEqual(-(a*a).trace(),1)
                    self.assertEqual(ad[i].T,-ad[i])
                for i,j in combinations(range(d),2):
                    self.assertEqual((t[i]*t[j]).trace(),0)
                    comm = t[i]*t[j]-t[j]*t[i]
                    self.assertEqual(comm,sum((x*a for x,a in zip(ad[i][:,j],t)),s.zeros(t[0].rows)))

    def test_fermions(self):
        out = build(example("fermions"),generators=True)["contractions"]
        self.assertEqual([x["count"] for x in out],[1,1,1,1,0])
        self.assertEqual(out[0]["tensors"],out[1]["tensors"])
        self.assertIn("bar(D(i0)) P_L D(i1)",out[0]["four_component"])
        self.assertIn("bar(N(i0)) P_L N(i1)",out[2]["four_component"])
        self.assertNotIn("four_component",out[-1])

    def test_spin(self):
        u,v = s.Matrix(s.symbols("u:4")),s.Matrix(s.symbols("v:4"))
        self.assertEqual(u.T*C*PL*v,u[:2,:].T*EPS*v[:2,:])
        self.assertEqual((C*PL).T,-C*PL)

    def test_chiral(self):
        m = Model(dict(gauge_groups=[dict(name="X",group="U1")],fields=[
            dict(name="D",type="dirac",representations={"X":1},right_representations={"X":2}),
            dict(name="h",type="complex_scalar",representations={"X":1})]))
        self.assertFalse(solve(m,["D.Rc","D.L"]))
        self.assertTrue(solve(m,["D.Rc","D.L","h"]))

    def test_majorana(self):
        with self.assertRaises(ValueError):
            single("SU",2,"majorana")
        self.assertTrue(solve(single("SO",3,"majorana"),["a","a"]))

    def test_antisymmetric(self):
        m = single("SU",2)
        self.assertEqual(solve(m,["a","a"]),[])
        self.assertEqual(len(solve(m,["a","a"],ordered=True)),1)
        self.assertEqual(len(solve(m,["a*","a"])),1)
        self.assertEqual(len(solve(m,["a","a","a*","a*"])),1)

    def test_fermion_statistics(self):
        m = single("SU",2,"weyl")
        self.assertFalse(solve(m,["a","a"]))
        m.spec["fields"][0]["generations"]=2
        self.assertTrue(solve(Model(m.spec),["a[1]","a[2]"]))
        with self.assertRaises(ValueError):
            solve(m,["a"]*4)

    def test_quartic(self):
        m=example("orthogonal")
        self.assertEqual([x["count"] for x in build(m)["contractions"]],[2,1])
        self.assertEqual(len(solve(m,["phi"]*4,ordered=True)),3)

    def test_exceptional(self):
        m=example("exceptional")
        out=build(m)["contractions"]
        self.assertEqual([x["count"] for x in out],[1,1,0])
        self.assertEqual(len(out[1]["tensors"][0]),42)

    def test_product(self):
        self.assertEqual([x["count"] for x in build(example("product"))["contractions"]],[1,1,0])

    def test_custom(self):
        m=Model(dict(gauge_groups=[dict(name="X",group="U1")],fields=[
            dict(name="a",type="complex_scalar",representations={"X":{"matrices":[[[0,1],[-1,0]]]}})]))
        self.assertEqual(len(solve(m,["a","a"])),1)
        with self.assertRaises(ValueError):
            single("SO",2,rep={"matrices":[[[1]]]})

    def test_limits(self):
        m=example("orthogonal")
        m.limits["components"]=12
        with self.assertRaises(ValueError):
            solve(m,["phi"]*4)

    def test_free_fields(self):
        m=Model({"fields":[dict(name="a",type="real_scalar")]})
        self.assertEqual(solve(m,["a"]*3),[{(0,0,0):1}])
        self.assertEqual(build(Model({"gauge_groups":[dict(name="G",group="SU",N=3)]}))
                         ["gauge_bosons"]["G"]["dimension"],8)

    def test_validation(self):
        with tempfile.TemporaryDirectory() as d:
            f=Path(d)/"input.yaml"
            f.write_text("fields: []\nfields: []")
            with self.assertRaises(ValueError):
                Model.load(f)
        with self.assertRaises(ValueError):
            single("USp",3)
        with self.assertRaises(ValueError):
            single("SU",3,"real_scalar")
        with self.assertRaises(ValueError):
            Model({"field":[]})
