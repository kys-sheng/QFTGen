import json
from pathlib import Path
import tempfile
import unittest

from qftgen.collider import catalogue, standard_model
from qftgen.collider_cli import main
from qftgen.virtual import decay_trees


def pair_fixture():
    t = standard_model()
    for p in ('P', 'A', 'B', 'C', 'X'):
        t.particle(p, p, 0)
    t.add('g', 'g', 'P', 'P')
    t.add('P', 'A', 'X', parameter='y1')
    t.add('A', 'B', 'X', parameter='y2')
    t.add('B', 'C', 'X', parameter='y3')
    t.add('C', 'X', 'X', parameter='y4')
    t.stable.update(('X','A','B','C'))
    return t


class Auto(unittest.TestCase):
    def test_ten_body(self):
        t = pair_fixture()
        options = dict(auto_mediators=True, depth=1, initial=['g','g'], primary_filter=['P','P'])
        result = catalogue(t, **options)
        self.assertEqual(result['max_final'], 10)
        h = next(x for x in result['histories'] if x['particles'] == ['X']*10)
        self.assertEqual(h['min_decay_vertices'], 8)
        self.assertEqual(len(h['virtual_trees']), 2)
        d = h['virtual_trees'][0]['diagrams'][0]
        self.assertEqual(d['mediators'], ['A','B','C'])
        self.assertEqual(d['propagator_count'], 3)
        self.assertEqual([x['parameters'] for x in d['vertices']], [['y1'],['y2'],['y3'],['y4']])
        self.assertEqual(result['min_decay_vertices']['10X'], 8)
        summary = catalogue(t, summary=True, **options)
        for k in summary:
            self.assertEqual(summary[k], result[k])
        for cap in [dict(max_virtual=2),dict(max_final=9),dict(max_decay=4)]:
            limited = catalogue(t, **options, **cap)
            self.assertNotIn('10X', limited['signatures'])
        self.assertEqual(catalogue(t)['max_final'], 5)

    def test_discovery(self):
        t = pair_fixture()
        self.assertEqual(decay_trees(t, 'P'), decay_trees(t, 'P', set(t.anti)-t.sm))
        self.assertNotIn(('X',)*5, decay_trees(t, 'P', max_virtual=2))
        for bad in [dict(max_final=11),dict(max_decay=6),dict(max_virtual=4),
                    dict(via=['A']),dict(primary_filter=['unknown'])]:
            with self.assertRaises(ValueError):
                catalogue(t, auto_mediators=True, **bad)

    def test_sm_scope(self):
        t = standard_model()
        opts = dict(auto_mediators=True, virtual_parents=['h'], primary_filter=['h'],
                    depth=1, max_decay=3, include_sm=True)
        self.assertFalse(catalogue(t, **opts)['used_mediators'])
        r = catalogue(t, include_sm_mediators=True, **opts)
        self.assertIn('W+', r['used_mediators'])
        self.assertIn('W+ + l- + MET', r['virtual_signatures'])

    def test_cli_pair(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)/'out.json'
            spec = Path(__file__).resolve().parents[1]/'examples/sm_virtual.yaml'
            main([str(spec), '--auto-mediators', '--primary','B','B','--depth','1',
                  '--max-decay','3','--summary','-o',str(out)])
            r = json.loads(out.read_text())
            self.assertIn('6j', r['virtual_signatures'])
            self.assertIn('S', r['used_mediators'])
