import sqlite3
import tempfile
from pathlib import Path
import unittest
from itertools import combinations_with_replacement
from qftgen import Model,compile_model,cache
from qftgen.dataset import generate,extract
from qftgen.search import multiset,Space,fingerprint
from qftgen.anomalies import anomalies


def config():
    return dict(families=[dict(gauge_groups=[dict(name='X',group='U1')],
        pools=[dict(choose=[1,3],options=[dict(type='weyl',representations={'X':q})
            for q in [-1,0,1]])])])


class Dataset(unittest.TestCase):
    def test_index(self):
        for size in range(1,6):
            for n in range(5):
                for i,t in enumerate(combinations_with_replacement(range(size),n)):
                    self.assertEqual(tuple(multiset(size,n,i)),t)
        space=Space(config(),99)
        self.assertEqual(len({fingerprint(space.at(i)) for i in range(space.size)}),19)

    def test_repeat(self):
        spec=dict(gauge_groups=[dict(name=k,group='SU',N=2) for k in 'AB'],
                  fields=[dict(type='weyl',representations={'A':'fundamental'},generations=2)])
        x=fingerprint(spec)
        spec['fields']=[dict(type='weyl',representations={'B':{'dynkin':[1]}})]*2
        self.assertEqual(x,fingerprint(spec))
        spec['fields'][0]=dict(type='weyl',representations={'A':'fundamental'})
        self.assertNotEqual(x,fingerprint(spec))

    def test_resume(self):
        with tempfile.TemporaryDirectory() as folder:
            a,b=[Path(folder)/n for n in 'ab']
            generate(config(),a,5,batch=4)
            generate(config(),a,14,resume=True,workers=2,batch=3)
            generate(config(),b,14,batch=5)
            def rows(path):
                db=sqlite3.connect(path)
                out=db.execute('SELECT * FROM models ORDER BY id').fetchall()
                db.close()
                return out
            self.assertEqual(rows(a),rows(b))
            with self.assertRaises(ValueError):
                generate(config(),a,15,seed=8,resume=True)
            with self.assertRaises(FileExistsError):
                generate(config(),a,15)

    def test_audit(self):
        root=Path(__file__).resolve().parents[1]
        m=Model.load(root/'examples/sm1.yaml')
        self.assertFalse(anomalies(m))
        m.spec['fields'].pop()
        self.assertTrue(anomalies(Model(m.spec)))
        with tempfile.TemporaryDirectory() as folder:
            c=config()
            c.update(anomalies='require',mode='exhaustive')
            summary=generate(c,Path(folder)/'checked',None)
            self.assertGreater(summary['skipped']['anomaly'],0)
            self.assertEqual(summary['accepted'],5)

    def test_cache(self):
        with tempfile.TemporaryDirectory() as folder:
            try:
                for k in ['qed','two_doublets','exceptional']:
                    spec=Model.load(Path(__file__).resolve().parents[1]/'examples'/(k+'.yaml')).spec
                    if k=='exceptional': spec['fields']=spec['fields'][:1]
                    cache.configure(None)
                    base=compile_model(Model(spec))
                    for _ in range(2):
                        cache.configure(folder)
                        from qftgen.groups import algebra
                        algebra.cache_clear()
                        self.assertEqual(compile_model(Model(spec)),base)
                    self.assertGreater(cache.stats['disk'],0)
            finally:
                cache.configure(None)

    def test_export(self):
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'sample.sqlite'
            result=generate(dict(config(),ufo='require',diagonal=True),path,2)
            self.assertEqual(result['ufo'],{'python_checked':2})
            db=sqlite3.connect(path)
            dest=path.parent/'sample'
            extract(db,1,dest,True,True)
            self.assertTrue((dest/'ModelUFO/vertices.py').is_file())
            self.assertTrue((dest/'ufo.zip').is_file())
            db.close()
