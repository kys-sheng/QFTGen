import json
from pathlib import Path
import tempfile
import sqlite3
import unittest
import sympy as s
from qftgen import Model,compile_model,reduction,latex
from qftgen.compact import expanded,entries
from qftgen.dataset import generate,extract
from qftgen.vertices import Rules

ROOT=Path(__file__).resolve().parents[1]
def sample():
    return dict(gauge_groups=[dict(name=k,group='SU',N=2) for k in 'AB'],
      fields=[dict(name='H',type='complex_scalar',representations=dict(A='fundamental',B='fundamental')),
              dict(name='a',type='weyl',representations=dict(A='fundamental')),
              dict(name='b',type='weyl',representations=dict(B='fundamental'))])

def table(data):
    result={}
    for t in data['operators']:
        result.setdefault(tuple(t['slots']),[]).append({tuple(i):s.sympify(v) for i,v in t['tensor']})
    return result

class Compact(unittest.TestCase):
    def test_span(self):
        for m in (Model(sample()),Model.load(ROOT/'examples/product.yaml'),
                  Model(dict(fields=[dict(name='X',type='real_scalar')]))):
            old=compile_model(m,tensor_format='expanded')
            new=compile_model(m,tensor_format='factorized')
            self.assertEqual(old['real_parameter_count'],new['real_parameter_count'])
            a,b=table(old),table(expanded(m,new))
            self.assertEqual(a.keys(),b.keys())
            for key,ts in a.items():
                self.assertEqual(len(ts),len(b[key]))
                union=ts+b[key]
                indices=sorted(set().union(*union))
                mat=s.Matrix([[v.get(i,0) for i in indices] for v in union])
                self.assertEqual(mat.rank(),len(ts))
                self.assertEqual(mat[len(ts):,:].rank(),len(ts))
            self.assertIn('Component tables',latex(m,new,components=True))

    def test_projection(self):
        from qftgen.reduction import project
        m=Model(sample())
        data=compile_model(m,tensor_format='factorized')
        red=reduction(m,tensor_format='factorized')
        targets={t['tensor_id']:{tuple(i):s.sympify(v) for i,v in entries(m,data,t)} for t in data['operators']}
        for block in red['blocks']:
            for ids,row in zip(block['ordered'],block['P']):
                term=dict(slots=block['slots'],products=[['1',ids]])
                raw={tuple(i):s.sympify(v) for i,v in entries(m,red,term)}
                expected=project(block['slots'],raw)
                actual={}
                for k,v in zip(block['tensor_ids'],row):
                    for i,x in targets[k].items(): actual[i]=actual.get(i,0)+x*s.sympify(v)
                self.assertEqual(expected,{i:x for i,x in actual.items() if x})

    def test_vertices(self):
        m=Model(sample())
        data=compile_model(m,tensor_format='factorized')
        a=Rules(m,data)
        b=Rules(m,expanded(m,data))
        self.assertEqual(a.vertices,b.vertices)
        self.assertEqual(a.mapping,b.mapping)
        self.assertIn('yukawa',data['counts'])

    def test_database(self):
        spec=sample()
        config=dict(tensor_format='factorized',families=[spec],ufo='require',diagonal=True)
        with tempfile.TemporaryDirectory() as tmp:
            db=Path(tmp)/'set.db'
            self.assertEqual(generate(config,db,1)['accepted'],1)
            out=Path(tmp)/'example'
            con=sqlite3.connect(db)
            try: extract(con,1,out,ufo=True,diagonal=True)
            finally: con.close()
            self.assertTrue((out/'ModelUFO/manifest.json').exists())
            self.assertIn('library',json.loads((out/'lagrangian.json').read_text()))

    def test_limits(self):
        spec=sample()
        spec['limits']=dict(components=16)
        m=Model(spec)
        self.assertEqual(compile_model(m)['tensor_format'],'factorized')
        with self.assertRaises(ValueError): compile_model(m,tensor_format='expanded')
        m.limits['components']=15
        with self.assertRaisesRegex(ValueError,'exceeds'): compile_model(m)

    def test_explicit_and_discrete(self):
        from qftgen.__main__ import build
        spec=sample()
        spec['global_symmetries']=[dict(name='D',group='Z',N=3)]
        spec['fields'][0]['charges']={'D':1}
        spec['contractions']=[['H','H'],['H','H*'],['H','H','H*','H*']]
        for ordered in [True,False]:
            m=Model(spec)
            a=build(m,ordered,tensor_format='expanded')
            b=build(m,ordered,tensor_format='factorized')
            self.assertEqual([x['count'] for x in a['contractions']],[len(x['products']) for x in b['contractions']])
            self.assertEqual(b['contractions'][0]['count'],0)
