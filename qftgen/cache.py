"""Content-addressed, process-safe cache for exact matrices and tensors."""
from collections import Counter, OrderedDict
from functools import lru_cache
import hashlib
import json
import os
from pathlib import Path
import tempfile
import zlib
import sympy as s
from .higher import number

root = None
stats = Counter()
_memory = OrderedDict()


def configure(path):
    global root
    root = Path(path) / ('qftgen04-sympy'+s.__version__) if path else None
    stats.clear()
    _memory.clear()
    if root:
        root.mkdir(parents=True,exist_ok=True)


def digest(x):
    return hashlib.sha256(json.dumps(x,sort_keys=True,separators=(',',':')).encode()).hexdigest()


@lru_cache(1024)
def block_id(block):
    return digest(pack_matrices(block))


def pack_matrices(mats):
    return [mats[0].rows,[[[i,j,str(x)] for (i,j),x in a.todok().items()] for a in mats]]


@lru_cache(4096)
def scalar(text):
    return number(text)


def read_matrices(data):
    n,rows=data
    return tuple(s.ImmutableSparseMatrix(n,n,{(i,j):scalar(x) for i,j,x in t}) for t in rows)


def pack_tensors(basis):
    return [[[i,str(x)] for i,x in t.items()] for t in basis]


def read_tensors(data):
    return [{tuple(i):scalar(x) for i,x in t} for t in data]


def lookup(kind,key,make,pack,restore):
    if root is None:
        return make()
    token=digest([kind,key])
    if token in _memory:
        stats['memory']+=1
        _memory.move_to_end(token)
        return _memory[token]
    path=root/token[:2]/token
    try:
        payload=zlib.decompress(path.read_bytes())
        if hashlib.sha256(payload[32:]).digest()!=payload[:32]:
            raise ValueError('checksum')
        value=restore(json.loads(payload[32:]))
        stats['disk']+=1
    except (FileNotFoundError,zlib.error,ValueError,TypeError,SyntaxError,KeyError):
        value=make()
        stats['computed']+=1
        raw=json.dumps(pack(value),separators=(',',':')).encode()
        path.parent.mkdir(exist_ok=True)
        with tempfile.NamedTemporaryFile(dir=path.parent,delete=False) as f:
            f.write(zlib.compress(hashlib.sha256(raw).digest()+raw))
        os.replace(f.name,path)
    _memory[token]=value
    if len(_memory)>512:
        _memory.popitem(last=False)
    return value
