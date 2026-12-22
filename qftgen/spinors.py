"""Chiral gamma basis, metric (+---), C = i gamma^2 gamma^0."""
import sympy as s

I2 = s.eye(2)
Z = s.zeros(2)
EPS = s.Matrix([[0,1],[-1,0]])
G0 = Z.row_join(I2).col_join(I2.row_join(Z))
G2 = Z.row_join(-s.I*EPS).col_join((s.I*EPS).row_join(Z))
C = s.I*G2*G0
PL = s.diag(1,1,0,0)


def lorentz():
    """Unbarred spinor pair, with the charge-conjugation matrix explicit."""
    return {"two_component_epsilon":[list(map(int,r)) for r in EPS.tolist()],
            "four_component_C_PL":[list(map(int,r)) for r in (C*PL).tolist()]}
