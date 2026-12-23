"""Small exact regression cases using the archived PyLie coordinates."""
import json
import unittest
from unittest.mock import patch

import sympy as sp
from qftgen import solve
from validation.pylie import alignment
from validation.pylie.__main__ import HERE, compare, model, paired, project, transport
from validation.pylie.cases import ANCHORS, LABELS, PRODUCTS, inputs


class PyLieTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads((HERE/'reference.json').read_text())
        cls.tensors = cls.data['tensors']
        with patch.object(alignment, 'ANCHORS', {'A1': ANCHORS['A1']}):
            cls.maps = alignment.align(cls.data['matrices'])

    def test_inventory(self):
        self.assertEqual(set(self.data['matrices']), set(LABELS))
        self.assertEqual(set(self.tensors), {' '.join(k) for k in inputs()})

    def test_wrong_sign_same_rank(self):
        names = ('doublet','doublet')
        qft = solve(model(names), names, ordered=True)
        raw = self.tensors['doublet doublet'][0]
        u = [self.maps[k] for k in names]
        row = transport(raw, u)
        self.assertTrue(compare(qft,[row],1,True)['ok'])
        bad = {idx: abs(x) for idx,x in row.items()}
        result = compare(qft,[bad],1,True)
        self.assertEqual((result['qftgen'],result['pylie'],result['union']), (1,1,2))
        self.assertFalse(result['ok'])
        self.assertEqual(project(row,names), {})

    def test_changed_basis(self):
        names = ('doublet',)*4
        qft = solve(model(names), names, ordered=True)
        a,b = [transport(t, [self.maps[k] for k in names])
               for t in self.tensors[' '.join(names)]]
        combo = {i: a.get(i,0)+sp.I*b.get(i,0) for i in a.keys() | b.keys()}
        self.assertTrue(compare(qft,[combo,b],2,True)['ok'])
        self.assertFalse(compare(qft,[a,a],2,True)['ok'])

    def test_aligned_triplet(self):
        names = ('doublet','doublet','triplet')
        qft = solve(model(names), names)
        raw = self.tensors[' '.join(names)][0]
        t = transport(raw, [self.maps[k] for k in names])
        self.assertTrue(compare(qft,[project(t,names)],1,False)['ok'])

    def test_exchange_both_indices(self):
        t = transport(self.tensors['doublet doublet'][0],[self.maps['doublet']]*2)
        m, names, tensors = paired(*PRODUCTS['SU2xSU2'], {('doublet','doublet'):[t]})
        self.assertTrue(compare(solve(m,names),[project(tensors[0],names)],1,False)['ok'])

    def test_invalid_generator(self):
        matrices = alignment.generators(self.data['matrices']['doublet'])
        matrices[0] = sp.zeros(2)
        q = alignment.algebra('SU',2)[0]
        with self.assertRaises(ValueError):
            alignment.coordinates(q,matrices,sp.eye(2))
