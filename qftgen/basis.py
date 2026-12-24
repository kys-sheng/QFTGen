"""Exact basis changes for contractions in common sparse component coordinates."""
from dataclasses import dataclass
import sympy as sp

from .cache import scalar


def _exact(value):
    if isinstance(value, str):
        value = scalar(value)
    if isinstance(value, int):
        value = sp.Integer(value)
    if not isinstance(value, sp.Expr) or value.has(sp.Float) or value.is_finite is False:
        raise ValueError("Use exact scalar values")
    return value


def _column(values, size):
    values = list(values)
    if len(values) != size:
        raise ValueError(f"Expected {size} coefficients")
    return sp.Matrix([_exact(x) for x in values])


def _scales(values, size):
    if values is None:
        return sp.eye(size)
    entries = _column(values, size)
    if any(v.is_zero is not False for v in entries):
        raise ValueError("Prefactors must be provably nonzero")
    return sp.diag(*entries)


@dataclass(frozen=True)
class BasisMap:
    """Columns are source contractions expressed in the target basis."""
    bare: sp.ImmutableMatrix
    forward: sp.ImmutableMatrix
    inverse: sp.ImmutableMatrix

    def to_target(self, coefficients):
        return (self.forward * _column(coefficients, self.forward.cols)).applyfunc(sp.simplify)

    def to_source(self, coefficients):
        return (self.inverse * _column(coefficients, self.inverse.cols)).applyfunc(sp.simplify)


def basis_change(source, target, *, source_prefactors=None, target_prefactors=None):
    """Solve S = T M and convert couplings by D_target^-1 M D_source.

    Supply two nonempty lists of independent sparse dictionaries, each in
    the same component coordinates. Align field, spin and index conventions
    before calling. No implicit complex conjugation or Hermitian completion.
    """
    source, target = list(source), list(target)
    n = len(source)
    if not n or n != len(target):
        raise ValueError("Expected equally sized nonempty bases")
    indices = dict.fromkeys(k for row in source + target for k in row)

    def matrix(rows):
        m = sp.Matrix(len(indices), n,
                      [_exact(row.get(i, 0)) for i in indices for row in rows])
        if m.free_symbols:
            raise ValueError("Basis tensors must have fixed numerical components")
        return m

    a, b = matrix(source), matrix(target)
    pivots = b.T.rref()[1]
    if len(pivots) != n:
        raise ValueError("Dependent target contractions")
    m = (b.extract(pivots, range(n)).inv() *
         a.extract(pivots, range(n))).applyfunc(sp.simplify)
    if any(sp.simplify(x) != 0 for x in b*m-a):
        raise ValueError("Contractions span different spaces")
    if m.rank() != n:
        raise ValueError("Dependent source contractions")
    ds = _scales(source_prefactors, n)
    dt = _scales(target_prefactors, n)
    forward = (dt.inv()*m*ds).applyfunc(sp.simplify)
    inverse = forward.inv().applyfunc(sp.simplify)
    if any(sp.simplify(x) != 0 for x in forward*inverse-sp.eye(n)):
        raise ArithmeticError("Coefficient round trip failed")
    return BasisMap(*(sp.ImmutableMatrix(x) for x in (m, forward, inverse)))
