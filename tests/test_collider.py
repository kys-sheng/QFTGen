import json
import sqlite3
import zlib
from pathlib import Path
import tempfile
import unittest

from qftgen import Model, compile_model
from qftgen.collider import standard_model, catalogue, production, consistent, decay_table
from qftgen.collider_sm import project
from qftgen.collider_cli import main
from qftgen.search import fingerprint

ROOT=Path(__file__).resolve().parents[1]/'examples'


class Collider(unittest.TestCase):
    def test_sm(self):
        t=standard_model()
        prod=production(t,5)
        self.assertIn((('d~','u'),('W+',)),prod)
        self.assertIn((('b','b~'),('h',)),prod)
        self.assertNotIn((('g','g'),('h',)),prod)
        self.assertNotIn((('b','b~'),('h',)),production(t,4))
        self.assertNotIn(('W+','W-'),decay_table(t)['Z'])
        self.assertNotIn(('W+','W-'),decay_table(t)['h'])
        self.assertEqual(catalogue(t)['production'],[])

    def test_inconsistent_branches(self):
        t=standard_model()
        for x in ['A','B']:
            t.particle(x,x,0)
        self.assertFalse(consistent(t,[('A','B','h'),('B','A','a')]))
        self.assertFalse(consistent(t,[('Z','B','a'),('B','h','a')]))
        self.assertTrue(consistent(t,[('A','B','B'),('B','h','a')]))

    def test_portal(self):
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)/'sig.json'
            main([str(ROOT/'sm_portal.yaml'),'--invisible','chi','-o',str(out)])
            r=json.loads(out.read_text())
            self.assertIn('j + MET',r['signatures'])
            self.assertTrue(all('MET' in label for label in r['signatures']))
            self.assertTrue(any(x['invisible_only'] for x in r['histories']))
            self.assertTrue(any('m(h) > m(chi) + m(chi)' in x['conditions'] for x in r['histories']))

    def test_pair_and_virtual(self):
        t=project(Model.load(ROOT/'sm_leptoquark.yaml').spec)
        with self.assertRaises(ValueError):
            t.configure(['S1'])
        r=catalogue(t,depth=1)
        p={(x['initial'],x['primary']):x for x in r['production']}
        pair=p[('g','g'),('S1','S1~')]
        self.assertEqual({x for x,_ in pair['paths']},{'s','t','u','contact'})
        self.assertEqual(p[('u','u~'),('e+','e-')]['production_class'],'SM_MODIFIED')
        self.assertEqual(p[('u','u~'),('e+','mu-')]['production_class'],'BSM_INDUCED')
        labels={r['histories'][i]['inclusive'] for i in pair['histories']}
        self.assertTrue({'2j + l+ + l-','2j + l+ + MET','2j + l- + MET','2j + MET'}<=labels)
        self.assertFalse(any(set(x['primary'])=={'S1'} for x in p.values()))
        small=catalogue(t,depth=1,max_final=3)
        self.assertTrue(all(len(x['particles'])<=3 for x in small['histories']))
        self.assertEqual(catalogue(t,depth=1),r)

    def test_readonly_batch(self):
        with tempfile.TemporaryDirectory() as tmp:
            db=Path(tmp)/'input.sqlite'
            out=Path(tmp)/'sigs.jsonl'
            con=sqlite3.connect(db)
            con.execute('CREATE TABLE models(id INTEGER, fingerprint TEXT, spec TEXT, lagrangian BLOB)')
            for i,file in enumerate(['sm1.yaml','sm_portal.yaml'],1):
                m=Model.load(ROOT/file)
                blob=zlib.compress(json.dumps(compile_model(m)).encode())
                con.execute('INSERT INTO models VALUES (?,?,?,?)',
                            (i,fingerprint(m.spec),json.dumps(m.spec),blob))
            con.commit()
            con.close()
            before=db.read_bytes()
            main([str(db),'--all-models','--invisible','chi','--summary','-o',str(out)])
            first,second=map(json.loads,out.read_text().splitlines())
            self.assertEqual(first['status'],'unavailable')
            self.assertIn('j + MET',second['signatures'])
            self.assertNotIn('histories',second)
            self.assertEqual(db.read_bytes(),before)

    def test_refuse_unresolved(self):
        with self.assertRaisesRegex(ValueError,'three generations'):
            project(Model.load(ROOT/'sm1.yaml').spec)
        spec=Model.load(ROOT/'sm_portal.yaml').spec
        del spec['fields'][-1]['charges']
        with self.assertRaisesRegex(ValueError,'mixing'):
            project(spec)

    def test_primitive(self):
        def theory(charges):
            return dict(gauge_groups=[dict(name=k,group='U1') for k in 'AB'],
                        fields=[dict(type='weyl',representations=dict(A=a,B=b)) for a,b in charges])
        a=theory([(1,2),(-2,3)])
        b=theory([('-3/2',6),(-1,-3)])
        self.assertNotEqual(fingerprint(a),fingerprint(b))
        self.assertEqual(fingerprint(a,'primitive'),fingerprint(b,'primitive'))
        c=theory([(1,2),(2,3)])
        self.assertNotEqual(fingerprint(a,'primitive'),fingerprint(c,'primitive'))
