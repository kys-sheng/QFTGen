"""Write a standalone, tree-level component UFO and an audit manifest."""
import json
from pathlib import Path
import tempfile
import re
import sys
import subprocess
from collections import Counter
import sympy as s
from .vertices import Rules

STRUCTURES = {
    "SSS":([1,1,1],"1"),
    "SSSS":([1,1,1,1],"1"),
    "FFSL":([2,2,1],"ProjM(2,1)"),
    "FFSR":([2,2,1],"ProjP(2,1)"),
    "FFVL":([2,2,3],"Gamma(3,2,-1)*ProjM(-1,1)"),
    "FFVR":([2,2,3],"Gamma(3,2,-1)*ProjP(-1,1)"),
    "VSS":([3,1,1],"P(1,2)-P(1,3)"),
    "VVSS":([3,3,1,1],"Metric(1,2)"),
    "VVV":([3,3,3],"Metric(1,2)*(P(3,1)-P(3,2))+Metric(2,3)*(P(1,2)-P(1,3))+Metric(1,3)*(P(2,3)-P(2,1))"),
    "VVVV1":([3]*4,"Metric(1,2)*Metric(3,4)"),
    "VVVV2":([3]*4,"Metric(1,3)*Metric(2,4)"),
    "VVVV3":([3]*4,"Metric(1,4)*Metric(2,3)"),
}

OBJECTS = '''"""Minimal UFO objects for this generated tree model."""
all_particles, all_parameters, all_vertices, all_couplings = [], [], [], []
all_lorentz, all_orders, all_functions = [], [], []
all_decays, all_propagators, all_form_factors = [], [], []

class UFOBaseClass:
    def __init__(self, **kw):
        vars(self).update(kw)
        self.registry.append(self)
    def get(self, name):
        return getattr(self,name)
    def set(self, name, value):
        setattr(self,name,value)
    def get_all(self):
        return vars(self)
    def __repr__(self):
        return self.name
    def nice_string(self):
        return str(vars(self))

class Particle(UFOBaseClass):
    registry = all_particles
    def anti(self):
        return next(x for x in all_particles if x.name == self.antiname)

class Parameter(UFOBaseClass):
    registry = all_parameters

class Vertex(UFOBaseClass):
    registry = all_vertices

class Coupling(UFOBaseClass):
    registry = all_couplings
    def pole(self, order):
        return self.value if order == 0 else "ZERO"

class Lorentz(UFOBaseClass):
    registry = all_lorentz

class CouplingOrder(UFOBaseClass):
    registry = all_orders

class Function(UFOBaseClass):
    registry = all_functions
'''

INIT = '''from . import object_library, function_library, parameters, particles
from . import coupling_orders, lorentz, couplings, vertices, write_param_card
from .object_library import (all_particles, all_parameters, all_vertices,
    all_couplings, all_lorentz, all_orders, all_functions)
gauge = [0]
__author__ = "QFTGen"
__version__ = "{version}"
'''

CARD = '''from pathlib import Path
if __package__:
    from .object_library import all_parameters
else:
    import importlib, sys
    root = Path(__file__).resolve().parent
    sys.path.insert(0,str(root.parent))
    all_parameters = importlib.import_module(root.name).all_parameters

def write_param_card(path="param_card.dat"):
    blocks = {}
    for p in all_parameters:
        if p.nature=="external":
            blocks.setdefault(p.lhablock,[]).append(
                "  %d  %.16e  # %s" % (p.lhacode[0],p.value,p.name))
    Path(path).write_text("".join("BLOCK "+b+"\\n"+"\\n".join(rows)+"\\n"
                                 for b,rows in blocks.items()))

if __name__=="__main__":
    write_param_card()
'''

CHECK = '''import sys, importlib, pathlib, math, cmath
path = pathlib.Path(sys.argv[1]).resolve()
sys.path.insert(0,str(path.parent))
u = importlib.import_module(path.name)
if u.__file__ is None or pathlib.Path(u.__file__).resolve().parent != path:
    raise ValueError("UFO package name conflicts with a loaded Python module")
assert len({p.pdg_code for p in u.all_particles})==len(u.all_particles)
env = {"complex":complex,"cmath":cmath}
for p in u.all_parameters:
    env[p.name] = p.value if p.nature=="external" else eval(p.value,env)
for c in u.all_couplings:
    x = eval(c.value,env)
    assert cmath.isfinite(x),c
for p in u.all_particles:
    assert p.anti().anti() is p and p.mass in u.all_parameters and p.width in u.all_parameters
for v in u.all_vertices:
    for (i,j),c in v.couplings.items():
        assert i<len(v.color) and c in u.all_couplings
        assert [p.spin for p in v.particles]==v.lorentz[j].spins
'''

def python_expr(expr):
    # Numeric radicals use cmath, real parameters remain symbolic.
    return s.pycode(expr).replace("math.","cmath.").replace("1j","complex(0,1)")


def write_files(folder,rules,color=None):
    if color:
        from .color import pack
        stream=pack(rules,color)
    else:
        stream=rules.records()
    def put(file,text):
        (folder/file).write_text(text+'\n')
    from . import __version__
    put('__init__.py',INIT.format(version=__version__))
    put('object_library.py',OBJECTS)
    put('function_library.py','from .object_library import Function, all_functions')
    put('write_param_card.py',CARD)
    put('coupling_orders.py',"""from .object_library import CouplingOrder, all_orders
NP = CouplingOrder(name='NP', expansion_order=99, hierarchy=1)""")
    par = ["from .object_library import Parameter, all_parameters",
           "ZERO = Parameter(name='ZERO', nature='internal', type='real', value='0.0', texname='0')"]
    card = ["BLOCK QFTGEN"]
    for i,(name,value) in enumerate(rules.params.items(),1):
        par.append(f"{name} = Parameter(name={name!r}, nature='external', type='real', value={value!r}, texname={name!r}, lhablock='QFTGEN', lhacode=[{i}])")
        card.append(f"  {i}  {value:.16e}  # {name}")
    put('parameters.py','\n'.join(par))
    put('param_card.dat','\n'.join(card))
    part = ["from .object_library import Particle, all_particles","from . import parameters as Param"]
    aliases = {}
    for i,(name,p) in enumerate(rules.particles.items(),1):
        aliases[name] = f'p{i}'
        line = {1:'dashed',2:'straight',3:'wavy'}[p['spin']]
        kw = {k:p[k] for k in ('pdg_code','name','antiname','spin')}
        kw.update(color=p.get("color",1),charge=0.,texname=name,antitexname=p['antiname'],line=line,
                  propagating=True,goldstoneboson=False,selfconjugate=name==p['antiname'])
        attrs = ', '.join(f'{k}={v!r}' for k,v in kw.items())
        part.append(f"p{i} = Particle({attrs}, mass=Param.{p['mass']}, width=Param.ZERO)")
    put('particles.py','\n'.join(part))
    lorentz = ["from .object_library import Lorentz, all_lorentz"]
    for name,(spins,structure) in STRUCTURES.items():
        lorentz.append(f"{name} = Lorentz(name={name!r}, spins={spins}, structure={structure!r})")
    put('lorentz.py','\n'.join(lorentz))
    cs = ["import cmath","from .object_library import Coupling, all_couplings"]
    vs = ["from .object_library import Vertex, all_vertices",
          "from . import particles as P, couplings as C, lorentz as L"]
    cache,records,counts = {},[],Counter()
    for i,(legs,terms) in enumerate(stream,1):
        couplings = []
        values = {}
        labels,structures=[],[]
        for term,(value,sources) in terms.items():
            label,lor=term if color else ('1',term)
            if label not in labels: labels.append(label)
            if lor not in structures: structures.append(lor)
            j=structures.index(lor)
            col=labels.index(label)
            order = len(legs)-2
            key = (value,order)
            if key not in cache:
                code = cache[key] = 'GC_'+str(len(cache)+1)
                expr = python_expr(value)
                cs.append(f"{code} = Coupling(name={code!r}, value={expr!r}, order={{'NP':{order}}})")
            couplings.append(f"({col},{j}): C.{cache[key]}")
            values[f"{col}:{lor}" if color else lor] = dict(coupling=cache[key],value=str(value),sources=sources)
        parts = ','.join('P.'+aliases[x] for x in legs)
        ls = ','.join('L.'+name for name in structures)
        vs.append(f"V_{i} = Vertex(name='V_{i}', particles=[{parts}], color={labels!r}, lorentz=[{ls}], couplings={{"+','.join(couplings)+"})")
        records.append(dict(name=f'V_{i}',particles=legs,terms=values,colors=labels))
        counts[''.join({1:'S',2:'F',3:'V'}[rules.particles[p]['spin']] for p in legs)] += 1
    put('couplings.py','\n'.join(cs))
    put('vertices.py','\n'.join(vs))
    out = dict(particles=rules.particles,vertices=records,counts=dict(counts),
               parameter_map=rules.mapping,set_to_zero=rules.zero,defaults=rules.params,
               slot_map={f'{k}[{i}]':p for (k,i),p in rules.names.items()},
               dirac_fields=sorted(rules.diracs),
               conventions='Incoming. Component color=1, no designated electromagnetic charge. Real diagonal masses, positive branch. Weyl slots outside dirac_fields are Majorana embeddings.')
    if color:
        out.update(color_factor=color,component_map=rules.component_map,
                   conventions='Native SU(3) with trace-one-half generators. Other factors component-expanded. No PDF assignment.')
    put('manifest.json',json.dumps(out,indent=2))
    return out


def export_ufo(model,data,path,*,diagonal=False,limit=100000,color=None):
    """Write to a fresh folder only. Validate import in a separate interpreter."""
    dest = Path(path).resolve()
    if dest.exists():
        raise FileExistsError(f'Choose a new UFO directory: {dest}')
    if not re.fullmatch('[a-zA-Z][a-zA-Z0-9_]*',dest.name):
        raise ValueError('Use a Python identifier for the UFO folder name')
    rules = Rules(model,data,limit)
    if rules.zero and not diagonal:
        raise ValueError('Use --diagonal to set these coefficients to zero: '+', '.join(rules.zero))
    dest.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        folder = Path(tmp)/dest.name
        folder.mkdir()
        result = write_files(folder,rules,color)
        proc = subprocess.run([sys.executable,'-I','-B','-c',CHECK,str(folder)],capture_output=True,text=True)
        if proc.returncode:
            raise ValueError(proc.stderr)
        folder.rename(dest)
    return result
