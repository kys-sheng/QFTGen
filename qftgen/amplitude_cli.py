"""Process-specific symbolic output with a separate, content-addressed cache."""
import argparse
from contextlib import closing
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import tempfile
import zlib

import sympy as sp
import yaml

from . import __version__, Model, ScalarTrees
from .cache import digest
from .vector_trees import VectorTrees, VectorAmplitude, vector_tex
from .fermion_trees import FermionTrees, SpinAmplitude, tex_symbols
from .model import StrictLoader


def load_source(path, model_id):
    if model_id is None:
        return yaml.load(path.read_text(),Loader=StrictLoader), None
    with closing(sqlite3.connect(path.resolve().as_uri()+'?mode=ro', uri=True)) as db:
        row = db.execute('SELECT spec,lagrangian FROM models WHERE id=?',(model_id,)).fetchone()
    if not row:
        raise ValueError(f'No model with id {model_id}')
    return json.loads(row[0]),row[1]


def render(amp, squared, simplify, basis=None):
    label = ' '.join(amp.incoming)+' > '+' '.join(amp.outgoing)
    lines = [r'\subsection*{\texttt{'+label.replace('_',r'\_').replace('~',r'\textasciitilde{}')
             .replace('>',r'\textgreater{}')+'}}']
    result = dict(process=label, masses=list(map(str,amp.masses)), diagrams=[],
                  final_state_factor=str(amp.symmetry_factor))

    symbols = tex_symbols() if basis else {}
    if isinstance(amp,VectorAmplitude):
        result['vector_legs'] = amp.vector_legs
        symbols.update(vector_tex())
    if basis:
        result['spinor_basis'] = basis
        lines.append(basis.capitalize()+r'-component spinors\par')
    def equation(lhs, expr):
        def latex(x):
            return sp.latex(x,symbol_names=symbols)
        rhs = latex(expr)
        if symbols and len(rhs)>180:
            num,den = sp.fraction(expr)
            terms = sp.Add.make_args(sp.expand_mul(num) if num.is_commutative else num)
            if len(terms)>1:
                rows = [latex(x) for x in terms]
                first = rows.pop(0)
                body = first+''.join(r'\\ &\quad '+('' if row.startswith('-') else '+ ')+row
                                     for row in rows)
                rhs = r'\begin{aligned}&'+body+r'\end{aligned}'
                if den!=1:
                    rhs = r'\frac{'+rhs+'}{'+latex(den)+'}'
        lines.append(r'\[\resizebox{\minof{\width}{0.96\linewidth}}{!}{$\displaystyle '
                     +lhs+' = '+rhs+r'$}\]')

    for i,d in enumerate(amp.diagrams,1):
        result['diagrams'].append(dict(channel=d.channel,mediator=d.mediator,
                                       denominator=str(d.denominator),amplitude=str(d.value)))
        lines.append(r'\noindent '+d.channel+
                     (r' exchange of \verb|'+d.mediator+'|' if d.mediator else ''))
        equation(r'\mathcal M_{'+str(i)+'}',d.value)
    total = sp.factor(amp.total) if simplify and not symbols else amp.total
    result['amplitude'] = str(total)
    if symbols and len(amp.diagrams)>1:
        lines.append(r'\[\mathcal M=\sum_{a=1}^{'+str(len(amp.diagrams))+r'}\mathcal M_a\]')
    else:
        equation(r'\mathcal M',total)
    if squared:
        square = sp.factor(amp.squared) if simplify else amp.squared
        result.update(squared=str(square),interference=[])
        if isinstance(amp,SpinAmplitude):
            result.update(initial_average=str(amp.initial_average),
                          averaged=str(amp.initial_average*square),
                          fermion_legs=amp.fermion_legs)
            lines.append(r'\par Sum over all spins and physical polarizations. '
                         r'The initial average multiplies this sum by $'+sp.latex(amp.initial_average)+'$.')
            if len(sp.latex(square))<350:
                equation(r'\sum |\mathcal M|^2',square)
            else:
                lines.append(r'\[\sum |\mathcal M|^2=\sum_i D_i+\sum_{i<j}I_{ij}\]')
            for i,j,z in amp.contributions:
                if i==j:
                    result['diagrams'][i-1]['squared'] = str(z)
                    equation('D_{'+str(i)+'}',z)
        else:
            equation(r'|\mathcal M|^2',square)
        for i,j,z in amp.interference():
            z = sp.factor(z) if simplify else z
            result['interference'].append(dict(diagrams=[i,j],value=str(z)))
            equation('I_{'+f'{i},{j}'+'}',z)
    lines.append(r'\noindent Separate final-state factor $'+sp.latex(amp.symmetry_factor)+'$.')
    return result, lines


def compute(spec,blob,args):
    data = json.loads(zlib.decompress(blob)) if blob is not None else None
    engine = VectorTrees if args.vectors else FermionTrees if args.spinor else ScalarTrees
    trees = engine(Model(spec),data,diagonal=args.diagonal,limit=args.max_vertices)
    processes = trees.processes(args.max_processes) if args.all_2to2 else [args.process]
    results = []
    tex = [r'\documentclass{article}',r'\usepackage{amsmath,graphicx,calc}',
           r'\begin{document}',r'\section*{Tree amplitudes}',
           r'Zero widths. The final-state factor is separate from $|\mathcal M|^2$.']
    if trees.zero:
        tex.append(r'\par Fixed to zero: '+', '.join(r'\verb|'+k+'|' for k in trees.zero)+'.')
    if args.vectors:
        tex.append(r'\par All $k_i$ flow in. Use transverse $\varepsilon_i$ and conjugate outgoing polarizations.')
        labels = set(args.process.replace('>',' ').replace('*','~').split())
        spin = any(trees.names[p] in labels for p in trees.fermions)
        if args.spinor and not spin:
            raise ValueError('Use --spinor only with external fermions')
        if spin and not args.spinor:
            raise ValueError('Select --spinor two, four or both for external fermions')
    if args.spinor:
        tex.extend([r'\par All $k_i$ flow in. Use $w_i=u_i$ for incoming and $w_i=v_i$ for outgoing legs in the crossed field basis.',
                    r'\par $w=(x,y)^T$, $C=\mathrm{diag}(\epsilon,-\epsilon)$, $\epsilon=i\sigma^2$.'])
    for process in processes:
        for basis in (('four','two') if args.spinor=='both' else (args.spinor,)):
            amp = trees.amplitude(process,basis=basis) if basis else trees.amplitude(process)
            result,lines = render(amp,args.squared,args.simplify,basis)
            results.append(result)
            tex.extend(lines)
    tex.append(r'\end{document}')
    return dict(version=__version__,model=spec.get('model'),set_to_zero=trees.zero,
                conventions='i M is the diagram sum. Real s,t,u and zero widths. '
                            'Mass order follows external legs. No phase space or identical-final factor included.',
                defaults=trees.defaults,processes=results), '\n'.join(tex)+'\n'


def cached(args):
    spec,blob = load_source(args.input,args.model)
    if args.no_cache:
        return (*compute(spec,blob,args),'off')
    token = digest([__version__,sp.__version__,spec,hashlib.sha256(blob).hexdigest() if blob else None,
                    args.process,args.all_2to2,args.squared,args.simplify,args.diagonal,
                    args.max_vertices,args.max_processes,args.spinor,args.vectors])
    folder = args.cache_dir/'amplitudes'/token[:2]
    path = folder/token
    try:
        payload = zlib.decompress(path.read_bytes())
        if hashlib.sha256(payload[32:]).digest()==payload[:32]:
            data,tex = json.loads(payload[32:])
            return data,tex,'hit'
    except (FileNotFoundError,zlib.error,ValueError):
        pass
    data,tex = compute(spec,blob,args)
    raw = json.dumps([data,tex]).encode()
    folder.mkdir(parents=True,exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=folder,delete=False) as tmp:
        tmp.write(zlib.compress(hashlib.sha256(raw).digest()+raw))
    os.replace(tmp.name,path)
    return data,tex,'miss'


def main(argv=None):
    parser = argparse.ArgumentParser(prog='qftgen amplitude',description=__doc__)
    parser.add_argument('input',type=Path,help='Model YAML or SQLite database with --model ID')
    parser.add_argument('--model',type=int)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--list-scalars',action='store_true',help='Show scalar component labels without computing amplitudes')
    mode.add_argument('--list-particles',action='store_true',help='List scalar, vector and fermion labels after resolving Dirac pairs')
    parser.add_argument('--vectors',action='store_true',help='Include external massless gauge bosons')
    parser.add_argument('--spinor',choices=['two','four','both'],help='Use fermionic trees and select spinor notation')
    mode.add_argument('--process',help='Example: "H H~ > S S"')
    mode.add_argument('--all-2to2',action='store_true',help='Connected scalar processes, no threshold cuts')
    parser.add_argument('--squared',action='store_true',help='Include squared amplitude and interference')
    parser.add_argument('--simplify',action='store_true',help='Factor expressions (can be expensive)')
    parser.add_argument('--diagonal',action='store_true',help='Apply the same zero restrictions as UFO export')
    parser.add_argument('--max-processes',type=int,default=1000)
    parser.add_argument('--max-vertices',type=int,default=100000)
    parser.add_argument('--no-cache',action='store_true')
    parser.add_argument('--cache-dir',type=Path,default=Path('.qftgen-cache'))
    parser.add_argument('--tex',type=Path)
    parser.add_argument('-o','--output',type=Path)
    args = parser.parse_args(argv)
    if args.vectors or args.spinor:
        if not args.process:
            parser.error('--vectors and --spinor require --process')
        if args.simplify and not args.squared:
            parser.error('For spinor and vector processes use --simplify with --squared')
    paths = [p.resolve() for p in (args.input,args.tex,args.output) if p]
    if len(set(paths)) != len(paths):
        parser.error('Choose separate input, JSON and TeX files')
    try:
        if args.list_particles:
            if args.tex:
                parser.error('Use --tex with a process')
            spec,blob = load_source(args.input,args.model)
            data = json.loads(zlib.decompress(blob)) if blob is not None else None
            trees = FermionTrees(Model(spec),data,diagonal=True,limit=args.max_vertices)
            text = json.dumps(dict(vectors=sorted(trees.names[p] for p in trees.names if p not in trees.external),
                                   fermions=sorted(trees.names[p] for p in trees.fermions),
                                   scalars=sorted(trees.names[p] for p in trees.external-trees.fermions)),indent=2)
            if args.output:
                args.output.write_text(text+'\n')
            else:
                print(text)
            return
        if args.list_scalars:
            if args.tex:
                parser.error('Use --tex with a process')
            spec,_ = load_source(args.input,args.model)
            labels = []
            for name,slot in Model(spec).slots.items():
                if slot.spinor:
                    continue
                for i in range(slot.dimension):
                    component = f':{i}' if slot.dimension>1 else ''
                    labels.append(name.rstrip('*')+component+('~' if name.endswith('*') else ''))
            text = json.dumps(dict(scalars=labels),indent=2)
            if args.output:
                args.output.write_text(text+'\n')
            else:
                print(text)
            return
        data,tex,status = cached(args)
        data['cache'] = status
        if args.model is not None:
            data['model_id'] = args.model
        if args.tex:
            args.tex.write_text(tex)
        text = json.dumps(data,indent=2)
        if args.output:
            args.output.write_text(text+'\n')
        else:
            print(text)
    except (ValueError,TypeError,KeyError,OSError,sqlite3.Error,zlib.error,yaml.YAMLError) as exc:
        parser.error(str(exc))
