"""Bounded parallel model compilation, single transactional SQLite writer."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from contextlib import closing
import io
import json
from pathlib import Path
import sqlite3
import sys
import tempfile
import zipfile
import zlib
import yaml
from . import __version__,cache,Model,compile_model,export_ufo,latex
from .model import StrictLoader
from .search import Space,fingerprint
from .anomalies import anomalies

SCHEMA="""
CREATE TABLE run (signature TEXT, config TEXT, seed INTEGER, capacity INTEGER, cursor INTEGER);
CREATE TABLE models (
 id INTEGER PRIMARY KEY, candidate INTEGER UNIQUE, fingerprint TEXT UNIQUE,
 gauge TEXT, fields INTEGER, operators INTEGER, real_parameters INTEGER,
 anomaly TEXT, ufo_status TEXT, spec TEXT, lagrangian BLOB, checks TEXT, ufo BLOB);
CREATE TABLE skipped(candidate INTEGER PRIMARY KEY, reason TEXT, detail TEXT);
CREATE INDEX by_gauge ON models(gauge);
CREATE INDEX by_size ON models(fields,operators);
"""


def compressed(x):
    return zlib.compress(json.dumps(x,separators=(',',':')).encode())


def archive(folder):
    buf=io.BytesIO()
    with zipfile.ZipFile(buf,'w',zipfile.ZIP_DEFLATED) as z:
        for f in sorted(folder.iterdir()):
            if f.is_file():
                info=zipfile.ZipInfo(folder.name+'/'+f.name)
                z.writestr(info,f.read_bytes(),compress_type=zipfile.ZIP_DEFLATED)
    return buf.getvalue()


def worker(job):
    spec,options=job
    before=cache.stats.copy()
    check={}
    try:
        model=Model(spec)
        status='unchecked'
        if options['anomalies']!='off':
            errors=anomalies(model)
            status='failed' if errors else 'passed'
            check['nonzero_traces']=errors
            if errors and options['anomalies']=='require':
                return 'anomaly',json.dumps(errors)
        data=compile_model(model,tensor_format=options.get("tensor_format","auto"))
    except ValueError as exc:
        if 'exceeds' in str(exc) or 'limits.solutions' in str(exc):
            return 'limit',str(exc)
        raise
    ufo=None
    state='deferred'
    if options['ufo']!='off':
        try:
            with tempfile.TemporaryDirectory() as tmp:
                folder=Path(tmp)/spec['model']
                out=export_ufo(model,data,folder,diagonal=options['diagonal'],limit=options['max_vertices'],color=options.get('color'))
                ufo=archive(folder)
                check.update(set_to_zero=out['set_to_zero'],vertices=len(out['vertices']))
                state='python_checked'
        except ValueError as e:
            if options['ufo']=='require':
                return 'ufo',str(e)
            state='failed'
            check['ufo_error']=str(e)
    gauge=' x '.join(g['group']+('('+str(g['N'])+')' if 'N' in g else '')
                     for g in spec['gauge_groups']) or 'none'
    return 'ok',(gauge,sum(f.get('generations',1) for f in spec['fields']),
                 len(data['operators']),data['real_parameter_count'],status,state,
                 json.dumps(spec),compressed(data),json.dumps(check),ufo),dict(cache.stats-before)


def info(db):
    seed,size,cursor=db.execute('SELECT seed,capacity,cursor FROM run').fetchone()
    return dict(seed=seed,capacity=size,processed=cursor,
                accepted=db.execute('SELECT count(*) FROM models').fetchone()[0],
                skipped=dict(db.execute('SELECT reason,count(*) FROM skipped GROUP BY reason')),
                ufo=dict(db.execute('SELECT ufo_status,count(*) FROM models GROUP BY ufo_status')))


def generate(config,path,count,seed=12345,workers=1,resume=False,cache_dir=None,batch=32):
    path=Path(path)
    if workers<1 or batch<1 or (count is not None and count<1):
        raise ValueError('workers, batch and count must be positive')
    space=Space(config,seed)
    options={k:config.get(k,'off') for k in ('anomalies','ufo')}
    for k in options:
        if options[k] is False: options[k]="off"
        if options[k] not in ('off','report','require'):
            raise ValueError(f'Use "off", report or require for {k}')
    options["tensor_format"]=config.get("tensor_format","auto")
    options['color']=config.get('color')
    options.update(diagonal=config.get('diagonal',False),max_vertices=config.get('max_vertices',100000))
    if type(options['diagonal']) is not bool:
        raise ValueError('diagonal must be a boolean')
    signature=cache.digest([__version__,config,seed])
    if path.exists() and not resume:
        raise FileExistsError('Database exists. Use --resume or choose a new path.')
    path.parent.mkdir(parents=True,exist_ok=True)
    folder=Path(cache_dir) if cache_dir else path.parent/'.qftgen-cache'
    folder.mkdir(exist_ok=True,parents=True)
    fresh=not path.exists()
    with closing(sqlite3.connect(path,timeout=60)) as db:
        if fresh:
            db.executescript('BEGIN;'+SCHEMA)
            db.execute('INSERT INTO run VALUES(?,?,?,?,0)',(signature,json.dumps(config),seed,space.size))
            db.commit()
        record=db.execute('SELECT signature,cursor FROM run').fetchone()
        if not record or record[0]!=signature:
            raise ValueError('Resume requires the same config, seed and engine version')
        cursor=record[1]
        accepted=info(db)['accepted']
        if count is not None and count<accepted:
            raise ValueError('Target below existing total')
        metrics=Counter()
        with ProcessPoolExecutor(max_workers=workers,initializer=cache.configure,initargs=(folder,)) as pool:
            while cursor<space.size and (count is None or accepted<count):
                end=min(space.size,cursor+batch)
                jobs=[]
                seen=set()
                for idx in range(cursor,end):
                    spec=space.at(idx)
                    key=fingerprint(spec,space.charge_basis)
                    if key in seen or db.execute('SELECT 1 FROM models WHERE fingerprint=?',(key,)).fetchone():
                        jobs.append((idx,key,None))
                    else:
                        seen.add(key)
                        jobs.append((idx,key,pool.submit(worker,(spec,options))))
                with db:
                    db.execute('BEGIN IMMEDIATE')
                    if cursor!=db.execute('SELECT cursor FROM run').fetchone()[0]:
                        raise RuntimeError('Another writer advanced this database')
                    for idx,key,task in jobs:
                        if task is None:
                            result=('duplicate',key)
                        else:
                            result=task.result()
                        if result[0]=='ok':
                            accepted+=1
                            db.execute('INSERT INTO models VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?)',
                                       (accepted,idx,key,*result[1]))
                            metrics.update(result[2])
                        else:
                            db.execute('INSERT INTO skipped VALUES(?,?,?)',(idx,*result))
                        cursor=idx+1
                        if accepted==count: break
                    db.execute('UPDATE run SET cursor=?',(cursor,))
                if cursor//1000!=(jobs[0][0]//1000):
                    print(f'{cursor} examined, {accepted} stored',file=sys.stderr,flush=True)
        return dict(info(db),cache=dict(metrics))


def extract(db,id,path,ufo=False,diagonal=False,color=None):
    row=db.execute('SELECT spec,lagrangian,checks,ufo FROM models WHERE id=?',(id,)).fetchone()
    if not row: raise ValueError('No such model')
    spec=json.loads(row[0])
    model=Model(spec)
    data=json.loads(zlib.decompress(row[1]))
    path=Path(path)
    if path.exists(): raise FileExistsError('Choose a fresh extraction directory')
    path.parent.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
        folder=Path(tmp)/'model'
        folder.mkdir()
        (folder/'input.yaml').write_text(yaml.safe_dump(spec,sort_keys=False))
        (folder/'lagrangian.json').write_text(json.dumps(data,indent=2))
        (folder/'lagrangian.tex').write_text(latex(model,data))
        (folder/'checks.json').write_text(row[2])
        if row[3]:
            (folder/'ufo.zip').write_bytes(row[3])
        if ufo:
            export_ufo(model,data,folder/'ModelUFO',diagonal=diagonal,color=color)
        folder.rename(path)


def main(argv):
    p=argparse.ArgumentParser(prog='qftgen '+argv[0])
    if argv[0]=='generate':
        p.add_argument('config',type=Path)
        p.add_argument('--db',type=Path,default=Path('models.sqlite'))
        p.add_argument('--count',type=int)
        p.add_argument('--workers',type=int,default=1)
        p.add_argument('--seed',type=int,default=12345)
        p.add_argument('--batch',type=int,default=32)
        p.add_argument('--cache-dir')
        p.add_argument('--resume',action='store_true')
        p.add_argument('--plan',action='store_true')
        p.add_argument('--unique',action='store_true',help='Count structural keys without compilation')
    else:
        p.add_argument('db',type=Path)
        if argv[0]=='extract':
            p.add_argument('id',type=int)
            p.add_argument('output',type=Path)
            p.add_argument('--ufo',action='store_true')
            p.add_argument('--color')
            p.add_argument('--diagonal',action='store_true')
    a=p.parse_args(argv[1:])
    try:
        if argv[0]=='generate':
            config=yaml.load(a.config.read_text(),Loader=StrictLoader)
            if a.plan or a.unique:
                space=Space(config,a.seed)
                print('Raw candidate count',space.size)
                if a.unique:
                    print('Distinct specifications',len({fingerprint(space.at(j),space.charge_basis) for j in range(space.size)}))
                return
            if a.count is None and config.get('mode')!='exhaustive':
                p.error('Specify --count in random mode')
            if a.db.resolve()==a.config.resolve(): p.error("Choose a separate database path")
            result=generate(config,a.db,a.count,a.seed,a.workers,a.resume,a.cache_dir,a.batch)
            print(json.dumps(result,indent=2))
            if a.count and result['accepted']<a.count:
                p.exit(2,'Candidate space exhausted before target\n')
        else:
            with closing(sqlite3.connect(a.db.resolve().as_uri()+'?mode=ro',uri=True)) as db:
                if argv[0]=='stats': print(json.dumps(info(db),indent=2))
                else: extract(db,a.id,a.output,a.ufo,a.diagonal,a.color)
    except (ValueError,TypeError,KeyError,OSError,sqlite3.Error,yaml.YAMLError) as exc:
        p.error(str(exc))
