import json
from pathlib import Path
import tempfile
import unittest

from qftgen.collider import catalogue, standard_model
from qftgen.collider_cli import main


class Compressed(unittest.TestCase):
    def compare(self, t, **options):
        full = catalogue(t, summary=True, **options)
        small = catalogue(t, compressed=True, **options)
        self.assertIsNone(small['history_count'])
        self.assertEqual(small['signature_count'], len(full['signatures']))
        self.assertNotIn('histories', small)
        for key in full.keys() - {'history_count'}:
            self.assertEqual(full[key], small[key], key)
        return small

    def test_incompatible_mass_orders(self):
        t = standard_model()
        for p in ('A','B'):
            t.particle(p, p, 0)
        t.add('g','g','A','B')
        t.add('A','B','a')
        t.add('A','e-','e+')
        t.add('B','mu-','mu+')
        r = self.compare(t, primary_filter=['A','B'], depth=1)
        self.assertNotIn('A + B + 2gamma', r['signatures'])
        self.assertIn('2l+ + 2l-', r['signatures'])

    def test_invisible_budget_and_virtual_union(self):
        t = standard_model()
        for p in ('P','A','B'):
            t.particle(p, p, 0)
        t.add('g','g','P','P')
        t.add('P','ve','ve~')
        for p in ('A','B'):
            t.add('P',p,'a')
            t.add(p,'vmu','vmu~')
        r = self.compare(t, primary_filter=['P','P'], auto_mediators=True,
                         max_final=5, depth=1, max_decay=3)
        self.assertIn('gamma + MET', r['virtual_signatures'])
        self.assertNotIn('2gamma + MET', r['signatures'])
        self.assertEqual(r['used_mediators'], ['A','B'])
        self.assertEqual(r['min_decay_vertices']['gamma + MET'], 3)

    def test_sm_mixed_paths(self):
        t = standard_model()
        t.particle('Y','Y',0)
        t.add('h','Y','a')
        t.add('Y','e-','e+')
        for include in (False, True):
            self.compare(t, initial=['b','b~'], include_sm=include, max_final=4,
                         virtual_parents=['h'], via=['Y','W+'], depth=2)

    def test_cli_and_limit(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)/'summary.json'
            spec = Path(__file__).resolve().parents[1]/'examples/sm_leptoquark.yaml'
            main([str(spec), '--auto-mediators', '--max-decay','3',
                  '--compressed','-o',str(out)])
            result = json.loads(out.read_text())
            self.assertEqual(result['signature_count'], 1233)
            self.assertIn('S1', result['used_mediators'])
        with self.assertRaisesRegex(ValueError, 'Compressed'):
            catalogue(standard_model(), compressed=True, include_sm=True, limit=1)
