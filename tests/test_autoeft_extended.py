"""Flavour and conjugation checks against AutoEFT 1.0.1."""
from pathlib import Path
import tempfile
import unittest

from validation.autoeft.extended.__main__ import HERE, compare, reference, validate


class AutoEFTComparison(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = validate(HERE/'raw')

    def test_inventory_and_counts(self):
        self.assertEqual(len(self.rows), 18)
        self.assertEqual(sum(len(row['autoeft']) for row in self.rows.values()), 60)
        for key, row in self.rows.items():
            with self.subTest(key=key):
                self.assertEqual(row['autoeft'], row['qftgen'])

    def test_flavour_exchange(self):
        triplet = self.rows['triplet/d4']['qftgen']
        self.assertEqual(triplet['L L S'], 3)
        self.assertEqual(triplet['L L T'], 6)
        self.assertEqual(self.rows['colour/d4']['qftgen']['Q Q X'], 3)
        self.assertEqual(self.rows['su5/d4']['qftgen']['H T T'], 3)

    def test_conjugate_counting(self):
        data = self.rows['abelian/d4']['qftgen']
        self.assertEqual(data['DL DRc S'], 4)
        self.assertEqual(data['DL+ DRc+ S'], 4)
        self.assertEqual(self.rows['neutral/d3']['qftgen'], {'S S S': 4})
        self.assertEqual(self.rows['su4/d4']['qftgen']['X X X X'], 1)

    def test_wrong_content_at_fixed_total(self):
        before = {'L L T': 6, 'L L S': 3}
        after = {'L L T': 5, 'L L S': 4}
        self.assertEqual(len(compare(after, before)), 2)
        self.assertEqual(len(compare({}, before)), 2)
        self.assertEqual(len(compare(after, {})), 2)

    def test_missing_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            stats = (HERE/'raw/neutral/3/stats.yml').read_bytes()
            (Path(tmp)/'stats.yml').write_bytes(stats)
            with self.assertRaisesRegex(ValueError, 'Incomplete'):
                reference(Path(tmp))
