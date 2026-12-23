"""Small smoke checks against the archived Sage output. Sage is optional."""
from copy import deepcopy
import json
from pathlib import Path
import unittest
from unittest.mock import patch

from validation.sagemath import __main__ as suite


class SageComparison(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.reference = json.loads(Path(suite.__file__).with_name('reference.json').read_text())

    def test_inventory(self):
        channels = [' '.join(names) for names in suite.QUERIES] + list(suite.PRODUCTS)
        self.assertCountEqual(channels, self.reference['channels'].keys())
        self.assertEqual(set(self.reference['representations']), set(suite.REPS))

    def test_projection(self):
        # Include all three reality types and a simultaneous permutation
        # of two pseudoreal factors. Keep large tensors out of routine tests.
        names = ('doublet', 'quark', 'triplet')
        products = {'SU2xSU2': suite.PRODUCTS['SU2xSU2']}
        with patch.object(suite, 'QUERIES', [(k, k) for k in names]), \
                patch.object(suite, 'PRODUCTS', products):
            actual = suite.calculate()
        for section, rows in actual.items():
            for key, row in rows.items():
                self.assertEqual(row, self.reference[section][key])
        self.assertEqual(actual['channels']['doublet doublet'], [1, 0])
        self.assertEqual(actual['channels']['SU2xSU2'], [1, 1])

    def test_real_declarations(self):
        names = ('doublet', 'quark', 'triplet')
        with patch.object(suite, 'REPS', {key: suite.REPS[key] for key in names}):
            self.assertEqual(suite.check_declarations(self.reference), [])
            wrong = deepcopy(self.reference)
            wrong['representations']['doublet'][1] = 1
            self.assertEqual(len(suite.check_declarations(wrong)), 2)

    def test_compare_detects_errors(self):
        changed = deepcopy(self.reference)
        changed['representations']['doublet'][1] = 1
        del changed['channels']['spin10 spin10 vector10']
        changed['channels']['unknown'] = [0, 0]
        changed['channels']['SU2xSU2'][1] = 0
        self.assertEqual(len(suite.compare(changed, self.reference)), 4)
