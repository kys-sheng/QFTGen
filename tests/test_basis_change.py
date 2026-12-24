import json
import unittest
from copy import deepcopy

import sympy as sp
import yaml

from qftgen import basis_change
from validation.autoeft.extended.__main__ import HERE
from validation.autoeft.extended.maps import convert
from validation.autoeft.extended.coefficients import block_map, to_parameters, from_parameters
from validation.autoeft.extended.tensors import parse, flavours


class Changes(unittest.TestCase):
    def test_exact_complex(self):
        target = [{0:1, 2:1}, {1:1}]
        source = [{0:1, 2:1, 1:sp.I}, {1:sp.sqrt(2)}]
        m = basis_change(source, target, source_prefactors=[-1,2], target_prefactors=['1/2',1])
        a,b = sp.symbols('a b')
        self.assertEqual(m.to_target([a,b]), sp.Matrix([-2*a, -sp.I*a+2*sp.sqrt(2)*b]))
        self.assertEqual(m.to_source(m.to_target([a,b])), sp.Matrix([a,b]))

    def test_bad_inputs(self):
        e, f = {0:1}, {1:1}
        for a,b in [([e],[f]),([e,e],[e,f]),([e,f],[e,e]),([],[]),
                    ([e],[e,f]),([{}],[e]),([{0:1.0}],[e]),([{0:'abs(1)'}],[e])]:
            with self.assertRaises(ValueError):
                basis_change(a,b)
        with self.assertRaises(ValueError):
            basis_change([e],[e],target_prefactors=[0])

    def test_unsupported(self):
        with self.assertRaises(ValueError):
            flavours([2,1],3)
        with self.assertRaises(ValueError):
            parse('+eps(1_1,1_1) * H(1_1)*H(2_1)', ['H','H'])


class AutoEFTMaps(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.models = json.loads((HERE/'basis_maps.json').read_text())['models']
        cls.specs = yaml.safe_load((HERE/'qftgen.yml').read_text())

    def test_regenerate(self):
        for name,spec in self.specs.items():
            with self.subTest(model=name):
                actual = convert(name,spec,HERE/'raw','auto')
                self.assertEqual(json.loads(json.dumps(actual)),self.models[name])

    def test_all_parameters(self):
        for blocks in self.models.values():
            params = {}
            for block in blocks:
                for p in block['qftgen']:
                    params[p['parameter']] = len(params)+1+(0 if p['real'] else sp.I)
            vectors = from_parameters(blocks,params)
            self.assertEqual(to_parameters(blocks,vectors),params)

    def test_pair(self):
        b = next(b for b in self.models['pair'] if len(b['bare'])==2)
        m = block_map(b)
        self.assertEqual(m.bare,sp.Matrix([[1,1],[4,0]]))
        self.assertEqual(m.to_target([1,2]),sp.Matrix([-12,-16]))
        with self.assertRaises(ValueError):
            to_parameters([b],[[sp.I,0]])
        bad = deepcopy(b)
        bad['inverse'][0][0] = '1'
        with self.assertRaises(ValueError):
            block_map(bad)

    def test_hc(self):
        blocks = self.models['neutral']
        vectors = [[0]*len(b['bare']) for b in blocks]
        index = next(i for i,b in enumerate(blocks) if b['qftgen'][0]['hc'])
        vectors[index][0] = 1
        with self.assertRaisesRegex(ValueError,'conjugate'):
            to_parameters(blocks,vectors)
