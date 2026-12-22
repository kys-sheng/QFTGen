import unittest
import json
from pathlib import Path
import sympy as s
from qftgen import Model, compile_model, latex, expand_interactions
from qftgen.compiler import hermitian_basis

EX = Path(__file__).resolve().parents[1]/"examples"


def example(name):
    return Model.load(EX/(name+".yaml"))


class TestCompiler(unittest.TestCase):
    def test_sm(self):
        m = example("sm1")
        data = compile_model(m)
        self.assertEqual(data["counts"],dict(mass2=1,quartic=1,yukawa=3))
        self.assertEqual(data["real_parameter_count"],11)
        terms = [t for t in data["operators"] if t["kind"]=="yukawa"]
        self.assertEqual({tuple(t["slots"]) for t in terms},
                         {("d.Rc","Q","H*"),("u.Rc","Q","H"),("e.Rc","L","H*")})
        self.assertTrue(all(t["add_hc"] and "P_L" in t["four_component"] for t in terms))
        self.assertEqual(json.loads(json.dumps(data)),data)
        tex = latex(m,data)
        self.assertIn("Two-component",tex)
        self.assertIn("Four-component",tex)

    def test_portal(self):
        m = example("portal")
        result = compile_model(m)
        self.assertEqual(result["counts"],dict(tadpole=1,mass2=2,cubic=2,quartic=3))
        self.assertTrue(all(not t["add_hc"] for t in result["operators"]))
        x = expand_interactions(m)
        S = s.Symbol("S[0]",real=True)
        self.assertEqual(x["quartic"].coeff(S,4),-s.Symbol("quartic_1",real=True)/24)

    def test_two_doublets(self):
        d = compile_model(example("two_doublets"))
        for kind,expected in [("mass2",4),("quartic",10)]:
            self.assertEqual(sum(1+int(t["add_hc"]) for t in d["operators"]
                                 if t["kind"]==kind),expected)
        self.assertEqual(d["real_parameter_count"],16)

    def test_self_conjugate_mixing(self):
        # A two-dimensional trivial representation has all four bilinears.
        basis = [{(i,j):s.S.One} for i in range(2) for j in range(2)]
        out = hermitian_basis(("h","h*"),("h*","h"),basis)
        self.assertEqual(len(out),4)
        self.assertTrue(any(x.has(s.I) for t in out for x in t.values()))
        for t in out:
            self.assertEqual(t,{(j,i):x.conjugate() for (i,j),x in t.items()})

    def test_complex_singlet(self):
        m = Model(dict(fields=[dict(name="z",type="complex_scalar")]))
        self.assertEqual(compile_model(m)["real_parameter_count"],14)
        for p in expand_interactions(m).values():
            self.assertEqual(s.expand(p-p.conjugate()),0)

    def test_qed_mass(self):
        m = Model(dict(gauge_groups=[dict(name="X",group="U1")],
                       fields=[dict(name="e",type="dirac",representations={"X":-1})]))
        d = compile_model(m)
        self.assertEqual(d["counts"],{"mass":1})
        t = d["operators"][0]
        self.assertEqual(t["prefactor"],"-1")
        self.assertIn("bar(e(i0)) P_L e(i1)",t["four_component"])
        p = expand_interactions(m)["mass"]
        self.assertEqual(p,p.conjugate())

    def test_majorana(self):
        m = Model(dict(fields=[dict(name="N",type="majorana",generations=2)]))
        terms = compile_model(m)["operators"]
        self.assertEqual([x["prefactor"] for x in terms],["-1/2","-1","-1/2"])
        self.assertTrue(all(x["add_hc"] for x in terms))

    def test_three_generations(self):
        spec = example("sm1").spec
        for f in spec["fields"][1:]:
            f["generations"]=3
        self.assertEqual(compile_model(Model(spec))["counts"]["yukawa"],27)

    def test_kinetic(self):
        m = Model(dict(gauge_groups=[dict(name=k,group="U1") for k in "XYZ"]))
        d = compile_model(m)
        self.assertEqual(d["real_parameter_count"],6)
        self.assertEqual(len(d["kinetic"]),6)
        self.assertEqual(d["operators"],[])

    def test_chiral_anomalous_allowed(self):
        m = Model(dict(gauge_groups=[dict(name="X",group="U1")],
                       fields=[dict(name="f",type="weyl",representations={"X":1})]))
        self.assertEqual(compile_model(m)["operators"],[])

    def test_charge_pruning_and_limit(self):
        m = example("two_doublets")
        m.limits["components"]=4
        with self.assertRaisesRegex(ValueError,"exceeds"):
            compile_model(m)
