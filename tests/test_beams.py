import json
from pathlib import Path
import tempfile
import unittest

from qftgen import Model
from qftgen.collider import catalogue, standard_model
from qftgen.collider_sm import project
from qftgen.collider_cli import main

ROOT = Path(__file__).resolve().parents[1]


class Beams(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.t = project(Model.load(ROOT/'examples/sm_portal.yaml').spec, invisible=['chi'])

    def test_crossing(self):
        for incoming, allowed, forbidden in [
                (['e-', 'u'], ('d', 've'), ('d~', 've~')),
                (['e-', 've~'], ('W-',), ('W+',)),
                (['a', 'a'], ('e+', 'e-'), ('h',)),
                (['W+', 'W-'], ('a', 'a'), ('h',))]:
            data = catalogue(self.t, initial=incoming, include_sm=True, depth=0, mechanisms=True)
            finals = {r['primary'] for r in data['production']}
            self.assertIn(allowed, finals)
            self.assertNotIn(forbidden, finals)

    def test_pools(self):
        t = self.t
        pp = catalogue(t, depth=0)
        self.assertEqual(pp, catalogue(t, beam_a=['@p'], beam_b=['@p'], depth=0))
        ep = catalogue(t, beam_a=['e-'], beam_b=['@p'], flavours=4, include_sm=True, depth=0)
        self.assertEqual(len(ep['incoming_pairs']), 9)
        self.assertTrue(all('e-' in r['initial'] for r in ep['production']))
        pools = dict(beam_a=['a','e-','a'], beam_b=['e-','a'], include_sm=True, depth=0)
        both = catalogue(t, **pools)
        self.assertEqual(len(both['incoming_pairs']), 3)
        self.assertEqual(both['signatures'], catalogue(t, compressed=True, **pools)['signatures'])
        for opts in [dict(beam_a=[]), dict(beam_a=['e-'],beam_b=[]),
                     dict(initial=['u','g'],beam_a=['u']), dict(initial=['missing','e+']),
                     dict(mechanisms=True,compressed=True)]:
            with self.assertRaises(ValueError):
                catalogue(t, **opts)

    def test_annihilation(self):
        options = dict(initial=['chi','chi'], depth=0, max_production=3)
        d = catalogue(self.t, mechanisms=True, **options)
        self.assertEqual(d['signatures'], catalogue(self.t, compressed=True, **options)['signatures'])
        self.assertTrue(all(p['production_class']=='BSM_EXTERNAL' for p in d['production']))
        self.assertIn('l+ + l-', d['signature_index'])
        self.assertTrue(any(len(p['primary']) == 3 and set(p['primary']) <= self.t.sm
                            for p in d['production']))
        self.assertEqual(d['signature_index']['l+ + l-']['bsm_fields'], ['chi'])

    def test_signature_links(self):
        t = project(Model.load(ROOT/'examples/sm_virtual.yaml').spec)
        d = catalogue(t, initial=['d','d~'], primary_filter=['B','B'], auto_mediators=True,
                      max_decay=3, depth=1, mechanisms=True)
        s = d['signature_index']['6j']
        self.assertEqual(s['bsm_fields'], ['B','S'])
        self.assertTrue(s['parameter_union'])
        self.assertFalse(s['unlabelled_vertices'])
        for i, j in s['links']:
            self.assertIn(j, d['production'][i]['histories'])
            self.assertEqual(d['histories'][j]['inclusive'], '6j')
            self.assertEqual(len(d['histories'][j]['mechanisms']), 2)
            self.assertEqual({x['topology'] for x in d['production'][i]['mechanisms']}, {'t','u'})

    def test_cli(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)/'out.json'
            main([str(ROOT/'examples/sm_portal.yaml'), '--beam-a','e-','mu-',
                  '--beam-b','e+','mu+', '--depth','0','--mechanisms','-o',str(out)])
            r = json.loads(out.read_text())
            self.assertEqual(len(r['incoming_pairs']),4)
            self.assertIn('2chi',r['signature_index'])

    def test_reference(self):
        ref = json.loads((ROOT/'validation/beams_results.json').read_text())
        self.assertFalse(ref['mismatches'])
        for beams, stats in ref['counts'].items():
            data = catalogue(self.t, initial=beams.split(), depth=0, include_sm=True)
            self.assertEqual(data['primary_counts'][2],stats['positive'])
