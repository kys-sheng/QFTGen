from itertools import product
import json
from pathlib import Path
import tempfile
import unittest

from validation.amplitudes.models import build
from validation.amplitudes.vertices import check

try:
    import numpy as np
except ImportError:
    np = None

if np is not None:
    from validation.amplitudes.reference import (
        dot, momenta, polarizations, scalar_qed, sq, squared, yang_mills,
    )
    from validation.amplitudes.__main__ import CARDS, POINTS


class VertexTests(unittest.TestCase):
    def test_vertices(self):
        for name,count in [('Abelian',11), ('Orthogonal',24)]:
            with tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp)/name
                info = build(name,path)
                self.assertEqual(check(path,name,info)['coefficients'],count)

    def test_wrong_sign(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'Orthogonal'
            info = build('Orthogonal',path)
            file = path/'couplings.py'
            file.write_text(file.read_text().replace('-complex(0,1)*cubic_1',
                                                     '+complex(0,1)*cubic_1'))
            with self.assertRaisesRegex(ValueError,'Wrong coupling'):
                check(path,'Orthogonal',info)


@unittest.skipIf(np is None, 'amplitude replay needs NumPy')
class AmplitudeTests(unittest.TestCase):
    def test_ward(self):
        for energy,cosine in POINTS:
            p = momenta(energy,cosine,0,0)
            for i in range(4):
                options = [(q,) if i==j else polarizations(q) for j,q in enumerate(p)]
                for pol in product(*options):
                    self.assertLess(abs(yang_mills(p,pol))/energy,1e-11)
            p = momenta(energy,cosine,70,0)
            for a in polarizations(p[2]):
                self.assertLess(abs(scalar_qed(p,(a,p[3])))/energy,1e-11)
            for b in polarizations(p[3]):
                self.assertLess(abs(scalar_qed(p,(p[2],b)))/energy,1e-11)

    def test_qed_analytic(self):
        for c in CARDS:
            m = c['fermion']
            for energy,cosine in POINTS:
                p = momenta(energy,cosine,m,0)
                self.assertAlmostEqual(sq(p[0]),m*m,places=7)
                a,b = (dot(p[0],x) for x in p[2:])
                r = m*m*(1/a+1/b)
                expected = c['g']**4*(a/b+b/a+2*r-r*r)
                self.assertAlmostEqual(squared('DD_VV',p,c), expected,places=12)

    def test_archived_madgraph(self):
        path = Path(__file__).resolve().parents[1]/'validation/amplitudes/results.json'
        data = json.loads(path.read_text())
        self.assertEqual(data['cards'], CARDS)
        channels = ('DD_SS','DD_VV','HH_SS','HH_VV','NN_SS','NN_NN','NN_VV','VV_WW','SS_SS')
        keys = [(r['channel'],r['card'],(r['energy'],r['cosine'])) for r in data['points']]
        self.assertCountEqual(keys, product(channels,range(len(CARDS)),POINTS))
        for row in data['points']:
            ch = row['channel']
            c = CARDS[row['card']]
            masses = dict(D=c['fermion'],N=c['fermion'],S=c['scalar'],H=c['charged'],V=0,W=0)
            p = momenta(row['energy'],row['cosine'],masses[ch[0]],masses[ch[-1]])
            val = squared(ch,p,c)
            self.assertGreater(val,0)
            self.assertAlmostEqual(row['madgraph']/val,1,delta=1e-9)
