import json,time,sqlite3,sys,yaml,platform
from pathlib import Path
from qftgen.dataset import generate
from qftgen import __version__
if __name__=='__main__':
    count=int(sys.argv[1]) if len(sys.argv)>1 else 1000
    workers=int(sys.argv[2]) if len(sys.argv)>2 else 2
    root=Path(sys.argv[3] if len(sys.argv)>3 else 'timings61')
    root.mkdir()
    cfg=yaml.safe_load(Path('configs/production.yaml').read_text())
    if len(sys.argv)>4: cfg['tensor_format']=sys.argv[4]
    for run in ('cold','warm'):
        db=root/(run+'.sqlite')
        t=time.perf_counter()
        stats=generate(cfg,db,count,workers=workers,seed=12345,cache_dir=root/'cache')
        sec=time.perf_counter()-t
        with sqlite3.connect(db) as con:
            assert con.execute('pragma integrity_check').fetchone()==('ok',)
            n,ops=con.execute('select count(distinct fingerprint),sum(operators) from models').fetchone()
            assert n==count
            if run=='warm':
                con.execute('attach ? as cold',(str(root/'cold.sqlite'),))
                assert not con.execute('select * from models except select * from cold.models limit 1').fetchone()
        result=dict(tensor_format=cfg.get('tensor_format','auto'),version=__version__,python=platform.python_version(),run=run,workers=workers,seconds=sec,models_per_second=n/sec,operators=ops,db_bytes=db.stat().st_size,stats=stats)
        print(json.dumps(result),flush=True)
        (root/(run+'.json')).write_text(json.dumps(result,indent=2))
