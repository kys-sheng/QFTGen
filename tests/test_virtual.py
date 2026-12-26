import json
from pathlib import Path
import tempfile
import unittest

from qftgen.collider import Theory, catalogue, standard_model
from qftgen.collider_cli import main
from qftgen.virtual import decay_trees, internal


class Virtual(unittest.TestCase):
    def test_charged_crossing_and_threshold(self):
        t = standard_model()
        trees = decay_trees(t, 'h', ['W+'], max_final=3)
        final = tuple(sorted(('W+', 'e-', 've~')))
        self.assertEqual(list(internal(trees[final][0])), ['W-'])
        self.assertIn(tuple(sorted(('W-', 'mu+', 'vmu'))), trees)
        self.assertFalse(any('W+' in f and 'W-' in f for f in trees))
        self.assertFalse(any('t' in f for f in trees))
        self.assertNotIn(('W+', 'W-'), trees)
        self.assertEqual(decay_trees(t, 'h', ['W-'], max_final=3), trees)

    def test_higgs_four_leptons(self):
        t = standard_model()
        final = tuple(sorted(('e+', 'e-', 'mu+', 'mu-')))
        trees = decay_trees(t, 'h', ['Z'], max_final=4)
        self.assertEqual(len(trees[final]), 1)
        self.assertEqual(list(internal(trees[final][0])), ['Z', 'Z'])
        self.assertNotIn(final, decay_trees(t, 'h', ['Z'], max_final=3))

    def test_branching_and_identical_legs(self):
        t = Theory()
        for p in 'PABCx':
            t.particle(p, p, 0)
        t.add('P', 'A', 'A')
        t.add('A', 'x', 'x')
        t.add('P', 'x', 'x', 'x')
        t.add('P', 'B', 'x')
        t.add('B', 'C', 'x')
        t.add('C', 'x', 'x', 'x')
        trees = decay_trees(t, 'P', ['A', 'B', 'C'])
        self.assertNotIn(('x',)*3, trees)
        self.assertEqual(len(trees[('x',)*4]), 1)
        self.assertEqual(list(internal(trees[('x',)*4][0])), ['A', 'A'])
        self.assertEqual(list(internal(trees[('x',)*5][0])), ['B', 'C'])
        self.assertNotIn(('x',)*5, decay_trees(t, 'P', ['B']))
        self.assertFalse(any('P' in f for f in trees))
        with self.assertRaises(ValueError):
            decay_trees(t, 'P', ['A'], limit=1)
        t.stable.add('P')
        self.assertFalse(decay_trees(t, 'P', ['A']))

    def test_virtual_bsm_only(self):
        t = standard_model()
        t.particle('Y', 'Y', 0)
        t.add('h', 'Y', 'a')
        t.add('Y', 'e-', 'e+')
        result = catalogue(t, virtual_parents=['h'], via=['Y'], depth=1,
                           max_final=3, initial=['b', 'b~'])
        h = next(x for x in result['histories'] if 'virtual_trees' in x and x['particles'] == ['a', 'e+', 'e-'])
        self.assertTrue(h['bsm_decay'])
        self.assertEqual(h['conditions'], ['m(h) > 0 + m(e-) + m(e-)'])
        self.assertIn('virtual_trees', h)
        self.assertIn(h['inclusive'], result['virtual_signatures'])
        with self.assertRaises(ValueError):
            catalogue(t, virtual_parents=['h'])
        with self.assertRaises(ValueError):
            catalogue(t, virtual_parents=['h'], via=['unknown'])

    def test_cli(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)/'out.json'
            spec = Path(__file__).resolve().parents[1]/'examples/sm_portal.yaml'
            main([str(spec), '--initial', 'b', 'b~', '--include-sm', '--summary',
                  '--virtual-parent', 'h', '--via', 'W+', '--depth', '1',
                  '--max-final', '3', '-o', str(out)])
            result = json.loads(out.read_text())
            self.assertIn('W+ + l- + MET', result['virtual_signatures'])
            self.assertNotIn('W+ + W- + gamma', result['virtual_signatures'])
