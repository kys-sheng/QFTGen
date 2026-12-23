"""Use the same Dynkin inputs and channels as the SageMath benchmark."""
from ..sagemath.cases import REPS, QUERIES, PRODUCTS

COMMIT = '04b219c2016f3fc4f2371d72607edc26a7e06364'
ANCHORS = {'A1':'doublet', 'A2':'quark', 'A3':'fund4', 'A4':'five',
           'B2':'vector5', 'C2':'symplectic', 'D4':'vector8', 'D5':'vector10',
           'G2':'seven'}
LABELS = dict(REPS, fund4=('SU', 4, 'A3', [1, 0, 0]))


def factors(pair, extra):
    return [(x,x) + ((extra[i],) if extra else ()) for i,x in enumerate(pair)]


def inputs():
    return list(dict.fromkeys(QUERIES + [names for pair, extra in PRODUCTS.values()
                                         for names in factors(pair, extra)]))
