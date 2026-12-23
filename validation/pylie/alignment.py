"""Align generators before looking at any Clebsch-Gordan coefficients."""
from collections import defaultdict
from functools import lru_cache

import sympy as s
from qftgen import algebra
from qftgen.groups import rep
from qftgen.higher import number
from .cases import ANCHORS, LABELS

scalar = lru_cache(None)(number)


def generators(record):
    n, matrices = record
    return [s.SparseMatrix(n, n, {(i,j):scalar(x) for i,j,x in m}) for m in matrices]


def anchor_map(family, d):
    """Columns are PyLie coordinates of the QFTGen defining basis.

    Pair opposite weights for classical orthogonal and symplectic groups.
    For G2 the zero weight precedes three real planes in octonion order.
    Every choice is subsequently verified against the generator matrices.
    """
    e = s.eye(d)
    if family.startswith('A'):
        return e
    if family == 'C2':
        return e[:, [0,1,3,2]] * s.diag(1,1,-1,1)
    columns = []
    for i in range(d//2):
        a, b = e[:,i], (-1)**i * e[:,d-1-i]
        columns.extend([(a+b)/s.sqrt(2), s.I*(a-b)/s.sqrt(2)])
    if d%2:
        columns.insert(0, e[:,d//2] * (s.I if d//2%2 else 1))
    # Choose the orientation preserving the D4 spinor labels and the
    # orientation of the three G2 planes in QFTGen's octonion convention.
    if family == 'D4':
        columns[0] *= -1
    if family == 'G2':
        columns[4] *= -1
        columns[6] *= -1
    return s.Matrix.hstack(*columns)


def coordinates(q, p, u):
    """Express U Q_a U^dagger in the orthogonal Hermitian PyLie basis."""
    if len(q) != len(p) or u.H*u != s.eye(u.rows):
        raise ValueError('incompatible defining bases')
    out = []
    norms = [(m*m).trace() for m in p]
    if not all(norms):
        raise ValueError("degenerate PyLie generator")
    for g in q:
        image = (u*g*u.H).expand()
        row = {}
        for j, m in enumerate(p):
            x = s.expand(sum(v*image[b,a] for (a,b),v in m.todok().items())/norms[j])
            if x:
                row[j] = x
        if (image - sum((x*p[j] for j,x in row.items()),s.zeros(u.rows))).expand() != s.zeros(u.rows):
            raise ValueError('defining generators span different subspaces')
        out.append(row)
    return out


def intertwiner(q, p, coords):
    """Solve B_a U = U Q_a with exact sparse elimination, up to scale."""
    d = q[0].rows
    if d != p[0].rows or len(p) != len(q):
        raise ValueError('representation size mismatch')
    pivots = {}
    for g, row in zip(q, coords):
        b = sum((x*p[j] for j,x in row.items()), s.zeros(d)).expand()
        equations = defaultdict(lambda: defaultdict(int))
        for (i,k), x in b.todok().items():
            for j in range(d):
                equations[i,j][k*d+j] += x
        for (k,j), x in g.todok().items():
            for i in range(d):
                equations[i,j][i*d+k] -= x
        for eq in equations.values():
            while eq:
                index = min(eq)
                value = s.expand(eq.pop(index))
                if not value:
                    continue
                if index not in pivots:
                    pivots[index] = {j:s.expand(-x/value) for j,x in eq.items() if x}
                    break
                for j,x in pivots[index].items():
                    eq[j] += value*x
    free = set(range(d*d))-pivots.keys()
    if len(free) != 1:
        raise ValueError(f'expected one intertwiner, got {len(free)}')
    values = [s.S.Zero]*(d*d)
    values[free.pop()] = s.S.One
    for i in sorted(pivots,reverse=True):
        values[i] = s.expand(sum(x*values[j] for j,x in pivots[i].items()))
    u = s.Matrix(d,d,values)
    gram = (u.H*u).expand()
    if not gram[0,0] or gram != gram[0,0]*s.eye(d):
        raise ValueError('singular or non-unitary intertwiner up to scale')
    for g, row in zip(q, coords):
        b = sum((x*p[j] for j,x in row.items()), s.zeros(d))
        if (b*u-u*g).expand() != s.zeros(d):
            raise ValueError('generator intertwining residual')
    return u


def align(matrices):
    result = {}
    for family, key in ANCHORS.items():
        kind, n = LABELS[key][:2]
        q = algebra(kind,n or 0)[0]
        u = anchor_map(family,q[0].rows)
        coords = coordinates(q, generators(matrices[key]), u)
        result[key] = u
        for k, (group, size, f, labels) in LABELS.items():
            if f != family or k == key:
                continue
            r = 'adjoint' if f=='G2' else dict(dynkin=labels)
            qrep = rep(dict(group=group,N=size or 0),r)
            try:
                result[k] = intertwiner(qrep, generators(matrices[k]), coords)
            except ValueError as exc:
                raise ValueError(f'{k}: {exc}') from exc
    return result
