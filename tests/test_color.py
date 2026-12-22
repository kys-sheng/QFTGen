from pathlib import Path
import tempfile
import unittest
import sympy as s
from qftgen import Model,compile_model,export_ufo
from qftgen.color import tables,fit
from qftgen.vertices import Rules

ROOT=Path(__file__).resolve().parents[1]
class Color(unittest.TestCase):
    def test_algebra(self):
        T,f,d=tables()
        for i,a in enumerate(T):
            for j,b in enumerate(T):
                comm=sum((f.get((i,j,k),0)*c for k,c in enumerate(T)),s.zeros(3))
                sym=sum((d.get((i,j,k),0)*c for k,c in enumerate(T)),s.zeros(3))
                self.assertEqual((a*b-b*a-s.I*comm).expand(),s.zeros(3))
                self.assertEqual((a*b+b*a-sym-s.eye(3)*int(i==j)/3).expand(),s.zeros(3))
        with self.assertRaises(ValueError): fit((3,-3),{(0,1):1})

    def test_examples(self):
        for file,count in [('native',15),('native_octet',8)]:
            model=Model.load(ROOT/'examples'/(file+'.yaml'))
            data=compile_model(model,tensor_format='factorized')
            original=Rules(model,data)
            with tempfile.TemporaryDirectory() as dest:
                info=export_ufo(model,data,Path(dest)/'TestColor',diagonal=True,color='C')
            self.assertEqual(len(info['vertices']),count)
            self.assertEqual(len(info['component_map']),len(original.particles))
            self.assertEqual(info['particles']['v1']['color'],8)
            self.assertGreater(len(original.vertices),count)
            print(file,len(original.vertices),count)
            if file=='native':
                ffv=next(v for v in info['vertices'] if v['colors']==['T(3,2,1)'])
                self.assertEqual(s.sympify(ffv['terms']['0:FFVL']['value']),-s.sqrt(2)*s.I*s.Symbol('g_C'))

    def test_unknown_color(self):
        model=Model(dict(gauge_groups=[dict(name='W',group='SU',N=2)]))
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaisesRegex(ValueError,'SU'):
                export_ufo(model,compile_model(model),Path(d)/'Bad',color='W')
