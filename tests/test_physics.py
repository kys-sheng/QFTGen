import unittest
from copy import deepcopy

from qftgen import Model, compile_model
from validation.physics.characters import reference
from validation.physics.checks import Mismatch, audit, validate
from validation.physics.__main__ import field, group


class PhysicsChecks(unittest.TestCase):
    def test_pseudoreal(self):
        spec = dict(gauge_groups=[group('G','SU',2)], fields=[
            dict(field('w','weyl',G='fundamental'),generations=2)])
        counts = validate(spec)
        self.assertEqual((counts['operators'],counts['forbidden']),(1,2))

    def test_characters(self):
        for n,count in [(2,1),(3,1),(4,2)]:
            spec = dict(gauge_groups=[group('G','SU',n)],
                        fields=[field('X','real_scalar',G='adjoint')])
            self.assertEqual(reference(spec)[2][('X',)*4],count)
        with self.assertRaisesRegex(ValueError,'reference weights'):
            reference(dict(gauge_groups=[group('G','SU',3)],
                           fields=[field('X','weyl',G={'dynkin':[2,1]})]))

    def test_corruption(self):
        spec = dict(gauge_groups=[group('G','SU',2)],
                    fields=[field('H','complex_scalar',G='fundamental'),field('N','majorana')])
        model = Model(spec)
        _,dual,counts = reference(spec)
        original = compile_model(model)
        audit(model,original,dual,counts)
        for error in ('nonzero gauge variation','non-Hermitian','spinor matrix',
                      'expected','chirality','Hermiticity flags'):
            data = deepcopy(original)
            mass = next(o for o in data['operators'] if o['kind']=='mass2')
            pair = next(o for o in data['operators'] if o['kind']=='mass')
            if error=='nonzero gauge variation':
                mass['tensor'].pop()
            elif error=='non-Hermitian':
                for entry in mass['tensor']:
                    entry[1] = 'I'
            elif error=='spinor matrix':
                pair['spin_contraction']['four_component_C_PL'][0][1] = -1
            elif error=='expected':
                data['operators'].remove(pair)
            elif error=='chirality':
                pair['four_component'] = pair['four_component'].replace('P_L','P_R')
            else:
                pair['add_hc'] = False
            with self.subTest(error=error), self.assertRaisesRegex(Mismatch,error):
                audit(model,data,dual,counts)
