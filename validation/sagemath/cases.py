"""Common inputs only. Each entry specifies both QFTGen and Sage conventions."""
# name: (QFTGen family, defining dimension, Sage type, Dynkin labels)
REPS = {
    'singlet2': ('SU', 2, 'A1', [0]),
    'doublet': ('SU', 2, 'A1', [1]),
    'triplet': ('SU', 2, 'A1', [2]),
    'quartet': ('SU', 2, 'A1', [3]),
    'quintet': ('SU', 2, 'A1', [4]),
    'septet': ('SU', 2, 'A1', [6]),
    'quark': ('SU', 3, 'A2', [1, 0]),
    'antiquark': ('SU', 3, 'A2', [0, 1]),
    'sextet': ('SU', 3, 'A2', [2, 0]),
    'antisextet': ('SU', 3, 'A2', [0, 2]),
    'octet': ('SU', 3, 'A2', [1, 1]),
    'fifteen': ('SU', 3, 'A2', [2, 1]),
    'six': ('SU', 4, 'A3', [0, 1, 0]),
    'five': ('SU', 5, 'A4', [1, 0, 0, 0]),
    'ten': ('SU', 5, 'A4', [0, 1, 0, 0]),
    'vector5': ('SO', 5, 'B2', [1, 0]),
    'traceless': ('SO', 5, 'B2', [2, 0]),
    'spin5': ('Spin', 5, 'B2', [0, 1]),
    'symplectic': ('USp', 4, 'C2', [1, 0]),
    'primitive': ('USp', 4, 'C2', [0, 1]),
    'mixed': ('USp', 4, 'C2', [1, 1]),
    'spin8': ('Spin', 8, 'D4', [0, 0, 1, 0]),
    'cospin8': ('Spin', 8, 'D4', [0, 0, 0, 1]),
    'vector8': ('Spin', 8, 'D4', [1, 0, 0, 0]),
    'spin10': ('Spin', 10, 'D5', [0, 0, 0, 0, 1]),
    'cospin10': ('Spin', 10, 'D5', [0, 0, 0, 1, 0]),
    'vector10': ('Spin', 10, 'D5', [1, 0, 0, 0, 0]),
    'seven': ('G2', None, 'G2', [1, 0]),
    'fourteen': ('G2', None, 'G2', [0, 1]),
}

# A repeated label denotes identical fields, distinct labels are separate species.
# Test each query before and after the identical-slot projection.
QUERIES = [(name, name) for name in REPS]
for name in ('doublet', 'triplet', 'quartet', 'quintet', 'septet', 'quark',
             'sextet', 'octet', 'six', 'vector5', 'symplectic', 'seven'):
    QUERIES.extend([(name,)*3, (name,)*4])
QUERIES += [
    ('doublet', 'doublet', 'triplet'),
    ('quark', 'antiquark'),
    ('quark', 'quark', 'antisextet'),
    ('quark', 'antiquark', 'octet'),
    ('sextet', 'antisextet', 'octet'),
    ('quark', 'quark', 'antiquark', 'antiquark'),
    ('five', 'ten', 'ten'),
    ('vector5', 'vector5', 'traceless'),
    ('symplectic', 'symplectic', 'primitive'),
    ('spin8', 'cospin8', 'vector8'),
    ('spin10', 'cospin10'),
    ('spin10', 'spin10', 'vector10'),
    ('seven', 'seven', 'fourteen'),
]

# X transforms in the outer product of the two indicated representations.
# The optional Y appears once. Only X is repeated in X X (Y).
PRODUCTS = {
    'SU2xSU2': (('doublet', 'doublet'), None),
    'SU2xUSp4': (('doublet', 'symplectic'), None),
    'SU2xSO5': (('doublet', 'vector5'), None),
    'SU2xSU3_antisymmetric': (('doublet', 'quark'), ('singlet2', 'quark')),
    'SU2xSU3_symmetric': (('doublet', 'quark'), ('triplet', 'antisextet')),
}
