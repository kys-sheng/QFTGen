import importlib.util
import json
from pathlib import Path
import random
import sqlite3
import tempfile
import unittest
from unittest.mock import patch

import sympy as sp

if importlib.util.find_spec('numpy'):
    import numpy as np
    from validation.amplitudes import randomized as check


@unittest.skipUnless(importlib.util.find_spec('numpy'),'requires NumPy')
class RandomValidation(unittest.TestCase):
    def test_seed_and_replay(self):
        path = Path(__file__).resolve().parents[1]/'validation/amplitudes/randomized_results.json'
        report = json.loads(path.read_text())
        self.assertEqual(check.summarize(report['cases']),report['summary'])
        self.assertEqual(report['summary']['points'],72)
        for old in report['cases']:
            case = check.fresh(old['index'],report['seed'],4,3)
            self.assertEqual(case['spec'],old['spec'])
            copied = check.replay(old)
            for original,job in zip(old['jobs'],copied['jobs']):
                self.assertEqual(original['process'],job['process'])
                for point in job['points']:
                    self.assertEqual(set(point),{'parameters','momenta'})

    def test_sqlite_sampling(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'cases.sqlite'
            db = sqlite3.connect(path)
            db.execute('CREATE TABLE models(id INTEGER PRIMARY KEY,spec TEXT)')
            for i in [3,20,100]:
                db.execute('INSERT INTO models VALUES (?,?)',(i,json.dumps({'model':str(i)})))
            db.commit()
            db.close()
            before = path.read_bytes()
            a = check.database_cases(path,19,3,2,4)
            self.assertEqual(a,check.database_cases(path,19,3,2,4))
            self.assertEqual({x['model_id'] for x in a},{3,20,100})
            self.assertEqual(path.read_bytes(),before)
            with self.assertRaises(ValueError):
                check.database_cases(path,19,4,2,4)

    def test_unequal_masses(self):
        masses = [19.,0.,47.,82.]
        p = check.kinematics(masses,512.,-.34)
        np.testing.assert_allclose(p[0]+p[1],p[2]+p[3])
        np.testing.assert_allclose([check.sq(q) for q in p],np.square(masses),atol=1e-10)
        values = check.compare(sp.Integer(3),{},p,2.)
        self.assertEqual(values['status'],'mismatch')
        self.assertEqual(check.compare(sp.S.Zero,{},p,0.)['status'],'zero')
        with self.assertRaises(ValueError):
            check.compare(sp.S.One,{},p,float('nan'))

    def test_record_mismatch_and_error(self):
        case = check.fresh(0,79,1,2,dict(fields=[dict(name='S',type='real_scalar')]))
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            with patch.object(check,'standalone',return_value=[(0,work,None)]), \
                 patch.object(check,'run_point',side_effect=[-1.,RuntimeError('test failure')]):
                check.execute(None,case,work)
        job, = case['jobs']
        self.assertIn('weighted_expression',job)
        self.assertEqual([p['status'] for p in job['points']],['mismatch','error'])
        self.assertEqual(check.summarize([case])['error'],1)

    def test_seeded_channel_selection(self):
        with tempfile.TemporaryDirectory() as tmp:
            case = check.fresh(0,79,4,3)
            _,_,info = check.prepare(case['spec'],Path(tmp))
            a = check.plan(info,random.Random(79),4,3)
            self.assertEqual(a,check.plan(info,random.Random(79),4,3))
            self.assertEqual(len({j['category'] for j in a}),4)
            self.assertNotEqual(a,check.plan(info,random.Random(80),4,3))
