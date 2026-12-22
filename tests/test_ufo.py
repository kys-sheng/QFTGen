import json
from pathlib import Path
import tempfile
import unittest
import sympy as s
from qftgen import Model, compile_model, expand_interactions, export_ufo, reduction
from qftgen.vertices import Rules

ROOT = Path(__file__).resolve().parents[1]
I = s.I

def load(example):
    return Model.load(ROOT/'examples'/(example+'.yaml'))


def rules(m):
    return Rules(m,compile_model(m))


def select(r,structure):
    return [(legs,terms[structure][0]) for legs,terms in r.records() if structure in terms]


class TestUFO(unittest.TestCase):
    def test_qed(self):
        r = rules(load('qed'))
        g = s.Symbol('g_X',real=True)
        for lor in ['FFVL','FFVR','VSS']:
            self.assertEqual(select(r,lor)[0][1],-I*g)
        self.assertEqual(select(r,'VVSS')[0][1],2*I*g**2)
        self.assertEqual(r.diracs,{'e'})
        self.assertEqual(r.particles[r.names['e.L',0]]['mass'],'Mmass_1')
        self.assertEqual(select(r,'FFSL')[0][1],-select(r,'FFSR')[0][1].conjugate())

    def test_scalar_derivatives(self):
        m = load('qed')
        r = rules(m)
        expr = expand_interactions(m)
        z,h,hb = s.Symbol('S[0]',real=True),s.Symbol('H[0]'),s.Dummy('hb')
        fields = {'S':z,'H':h,'H*':hb}
        for lor,key in [('SSS','cubic'),('SSSS','quartic')]:
            for legs,val in select(r,lor):
                xs = [fields[next(k for (k,i),p in r.names.items() if p==n)] for n in legs]
                self.assertEqual(I*s.diff(expr[key].xreplace({h.conjugate():hb}),*xs),val)

    def test_majorana_yukawa(self):
        m = Model(dict(fields=[dict(name='N',type='majorana'),dict(name='S',type='real_scalar')]))
        r = rules(m)
        self.assertEqual(select(r,'FFSL')[0][1],s.expand(-I*r.symbols['yukawa_1']))
        self.assertEqual(select(r,'FFSR')[0][1],s.expand(-I*r.symbols['yukawa_1'].conjugate()))

    def test_real_triplet(self):
        r = rules(Model.load(ROOT/'benchmarks/08_triplets.yaml'))
        self.assertEqual(len(select(r,'FFSL')),6)
        self.assertEqual(len(select(r,'FFSR')),6)
        self.assertEqual(select(r,'FFVL'),select(r,'FFVR'))
        self.assertEqual(len(select(r,'VSS')),3)

    def test_yang_mills(self):
        r = rules(Model(dict(gauge_groups=[dict(name='A',group='SU',N=2)])))
        g = r.symbols['g_A']
        # Orthogonal spatial polarizations: L4 = -g^2 |X cross Y|^2
        # in the trace-one SU(2) basis, f_123 = sqrt(2).
        X,Y = s.Matrix(s.symbols('x:3')),s.Matrix(s.symbols('y:3'))
        l4 = -g**2*X.cross(Y).dot(X.cross(Y))
        self.assertEqual(select(r,'VVV')[0][1],s.sqrt(2)*g)
        self.assertEqual(len(select(r,'VVVV1')),3)
        self.assertEqual(select(r,'VVVV1')[0][1],I*s.diff(l4,X[0],X[0],Y[1],Y[1]))
        self.assertEqual(select(r,'VVVV2')[0][1],I*s.diff(l4,X[0],Y[0],X[1],Y[1]))

    def test_product_seagull(self):
        m = Model(dict(gauge_groups=[dict(name=x,group='U1') for x in 'XY'],
                       fields=[dict(name='h',type='complex_scalar',representations={'X':2,'Y':-3})]))
        r = rules(m)
        self.assertIn('mix_1',r.zero)
        self.assertEqual(select(r,'VVSS')[1][1],-12*I*r.symbols['g_X']*r.symbols['g_Y'])

    def test_projection(self):
        m = Model(dict(gauge_groups=[dict(name='G',group='SO',N=3)],
                       fields=[dict(name='a',type='real_scalar',representations={'G':'vector'})]))
        b = reduction(m)['blocks'][-1]
        self.assertEqual(len(b['ordered']),3)
        # The null-space basis need not be the three conventional delta pairings.
        x = s.symbols('x:3')
        def polynomial(entries):
            return sum(s.Rational(v)*s.prod(x[i] for i in idx) for idx,v in entries)
        physical = polynomial(compile_model(m)['operators'][-1]['tensor'])
        self.assertEqual(s.expand(physical-sum(y*y for y in x)**2),0)
        from qftgen import reduce_coefficients
        c = s.symbols('c:3')
        out = reduce_coefficients(b,c)
        self.assertEqual(s.expand(sum(y*polynomial(z) for y,z in zip(c,b["ordered"]))
                                  -out[b["tensor_ids"][0]]*physical),0)
        self.assertEqual(s.Matrix(b['P']).rank(),1)
        for entries,(weight,) in zip(b['ordered'],b['P']):
            self.assertEqual(s.expand(polynomial(entries)-s.Rational(weight)*physical),0)
        m = Model(dict(gauge_groups=[dict(name='G',group='SU',N=2)],
                       fields=[dict(name='h',type='complex_scalar',representations={'G':'fundamental'})]))
        self.assertEqual(next(t for t in reduction(m)['blocks'] if t['slots']==['h','h'])['P'],[[]])

    def test_package(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)/'Example_UFO'
            m = load('qed')
            data = compile_model(m)
            with self.assertRaisesRegex(ValueError,'diagonal'):
                export_ufo(m,data,p)
            self.assertFalse(p.exists())
            with self.assertRaisesRegex(ValueError,'limit'):
                export_ufo(m,data,p,diagonal=True,limit=1)
            out = export_ufo(m,data,p,diagonal=True)
            self.assertIn('tadpole_1',out['set_to_zero'])
            self.assertEqual(json.loads((p/'manifest.json').read_text())['counts'],out['counts'])
            with self.assertRaises(FileExistsError):
                export_ufo(m,data,p,diagonal=True)

    def test_chiral(self):
        m = load('sm1')
        r = rules(m)
        self.assertFalse(r.zero)
        self.assertEqual(len(select(r,'FFSL')),14)
        self.assertEqual(len(select(r,'FFSR')),14)
        self.assertEqual(len(select(r,'VVV')),10)

    def test_g2(self):
        r = rules(Model(dict(gauge_groups=[dict(name='G',group='G2')])))
        self.assertEqual(len(r.particles),14)
        self.assertTrue(select(r,'VVVV1'))
