"""Enumerate symbolic two-beam signatures without phase-space sampling."""
import argparse
from contextlib import closing
import json
from pathlib import Path
import sqlite3
import zlib
import yaml
from . import __version__
from .amplitude_cli import load_source
from .collider import catalogue
from .collider_sm import project
from .search import fingerprint


def run(spec,blob,args,row_id,key=None):
    data=json.loads(zlib.decompress(blob)) if blob is not None else None
    theory=project(spec,data,invisible=args.invisible,stable=args.stable)
    result=catalogue(theory,flavours=args.flavours,depth=args.depth,max_final=args.max_final,
                     include_sm=args.include_sm,limit=args.limit,summary=args.summary,
                     max_production=args.max_production,initial=args.initial,
                     virtual_parents=args.virtual_parent,via=args.via,
                     auto_mediators=args.auto_mediators,include_sm_mediators=args.include_sm_mediators,
                     max_decay=args.max_decay,max_virtual=args.max_virtual,primary_filter=args.primary,
                     compressed=args.compressed,beam_a=args.beam_a,beam_b=args.beam_b,
                     mechanisms=args.mechanisms,dependencies=args.dependencies)
    result.update(version=__version__,model=spec.get('model'),model_id=row_id,
                  structural_id=key or fingerprint(spec),invisible=sorted(theory.invisible),
                  stable=sorted(theory.stable))
    return result


def stream(args):
    with closing(sqlite3.connect(args.input.resolve().as_uri()+'?mode=ro',uri=True)) as db:
        rows=db.execute('SELECT id,fingerprint,spec,lagrangian FROM models ORDER BY id')
        with args.output.open('x') as out:
            for row_id,key,raw,blob in rows:
                try:
                    result=run(json.loads(raw),blob,args,row_id,key)
                except (ValueError,TypeError,KeyError,zlib.error) as exc:
                    result=dict(model_id=row_id,structural_id=key,status='unavailable',reason=str(exc))
                out.write(json.dumps(result)+'\n')


def main(argv=None):
    parser=argparse.ArgumentParser(prog='qftgen collider',description=__doc__)
    parser.add_argument('input',type=Path)
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument('--model',type=int,help='SQLite model ID')
    mode.add_argument('--all-models',action='store_true',help='Stream SQLite catalogue rows as JSONL')
    parser.add_argument('--flavours',type=int,choices=[4,5],default=5)
    parser.add_argument('--max-production',type=int,choices=[2,3,4],default=2,
                        help='Maximum number of primary particles before decay (default 2)')
    parser.add_argument('--initial',nargs=2,metavar=('A','B'),help='Exact physical incoming pair, e.g. e- e+')
    parser.add_argument('--beam-a',nargs='+',help='First beam particle pool, @p for proton constituents')
    parser.add_argument('--beam-b',nargs='+',help='Second beam particle pool, @p for proton constituents')
    parser.add_argument('--virtual-parent',action='append',default=[],help='Enable multibody decays of this parent and conjugate')
    parser.add_argument('--via',action='append',default=[],help='Allow this virtual mediator and conjugate (repeatable)')
    parser.add_argument('--auto-mediators',action='store_true',help='Discover virtual BSM lines from vertices')
    parser.add_argument('--include-sm-mediators',action='store_true',help='Also allow SM exchange in automatic mode')
    parser.add_argument('--primary',nargs='+',help='Require this exact outgoing production state before decay')
    parser.add_argument('--max-decay',type=int,default=5,help='Maximum leaves per primary (2..5)')
    parser.add_argument('--max-virtual',type=int,default=3,help='Maximum propagators per virtual decay (1..3)')
    parser.add_argument('--depth',type=int,default=2)
    parser.add_argument('--max-final',type=int,help='Total leaves (2..10, default 10 with auto discovery, otherwise 5)')
    parser.add_argument('--limit',type=int,default=200000)
    parser.add_argument('--stable',action='append',default=[])
    parser.add_argument('--invisible',action='append',default=[])
    parser.add_argument('--include-sm',action='store_true')
    parser.add_argument('--dependencies',action='store_true',help='Track structural coupling products and mass labels per signature')
    parser.add_argument('--mechanisms',action='store_true',help='Index signatures by production and decay vertices (full output)')
    parser.add_argument('--compressed',action='store_true',help='Merge inclusive decay states before pairing (summary only)')
    parser.add_argument('--summary',action='store_true')
    parser.add_argument('-o','--output',type=Path)
    args=parser.parse_args(argv)
    if args.output and args.input.resolve()==args.output.resolve():
        parser.error('Choose separate input and output files')
    try:
        if args.all_models:
            if not args.output:
                parser.error('Choose a new JSONL output with -o')
            return stream(args)
        spec,blob=load_source(args.input,args.model)
        result=run(spec,blob,args,args.model)
        text=json.dumps(result,indent=2 if args.summary else None)
        if args.output:
            args.output.write_text(text+'\n')
        else:
            print(text)
    except (OSError,ValueError,TypeError,KeyError,sqlite3.Error,zlib.error,yaml.YAMLError) as exc:
        parser.error(str(exc))
