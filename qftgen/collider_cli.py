"""Enumerate symbolic pp signatures without phase-space sampling."""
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
                     virtual_parents=args.virtual_parent,via=args.via)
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
    parser.add_argument('--initial',nargs=2,metavar=('A','B'),help='Restrict to a parton pair, e.g. u d')
    parser.add_argument('--virtual-parent',action='append',default=[],help='Enable multibody decays of this parent and conjugate')
    parser.add_argument('--via',action='append',default=[],help='Allow this virtual mediator and conjugate (repeatable)')
    parser.add_argument('--depth',type=int,default=2)
    parser.add_argument('--max-final',type=int,default=5)
    parser.add_argument('--limit',type=int,default=200000)
    parser.add_argument('--stable',action='append',default=[])
    parser.add_argument('--invisible',action='append',default=[])
    parser.add_argument('--include-sm',action='store_true')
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
