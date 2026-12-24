# Converting operator bases

[Documentation](README.md) · QFTGen 0.7.3.1

## Convert two bases in common coordinates

The installed Python package exposes `basis_change`. Each dictionary is a
sparse column. A key identifies the same component monomial in both bases.
Use exact integers, rationals or algebraic SymPy numbers. Align field phases,
component order, Lorentz conventions and identical fields first.

```python
from sympy import symbols
from qftgen import basis_change

source = [{"u": 1, "v": 4}, {"u": 1}]
target = [{"u": 1}, {"v": 1}]
change = basis_change(source, target, target_prefactors=["-1/4", "-1/4"])
a, b = symbols("a b")
print(change.bare)
print(change.to_target([a, b]))
print(change.to_source([-12, -16]))  # column (1, 2)
```

With contractions as columns, the solver finds the exact matrix M in
$S = T M$. It selects independent component rows to solve the system and
then checks the equality on **all** components. It rejects dependent bases,
mismatched spans and singular rescalings. For source and target diagonal
prefactors $D_S$ and $D_T$, the coefficient convention is

$$
c_T = D_T^{-1} M D_S c_S.
$$

Both prefactor lists default to ones. The attributes `forward` and `inverse`
include these factors. There is no complex conjugation in this linear
change of coordinates. Hermitian completion is a separate step.

## Reproduce the AutoEFT maps

From the repository root, run either command after installation.

```bash
python -m validation.autoeft.extended.maps --model pair --report pair.json
python -m validation.autoeft.extended.maps --report all.json
```

The [archived maps](../validation/autoeft/extended/basis_maps.json) cover
the nine [0.7.3 benchmarks](validation.md). They contain 295 oriented
operators in 256 flavour blocks. Of those, 39 have two independent
contractions. The remaining 217 have one each. The report uses the
default compiler format. Add `--tensor-format factorized` to regenerate
maps for that format. Match the report to the same input, compiler version
and format because the compiler can select a different basis.

For each block, columns follow the `autoeft` list. Each entry identifies the
source file, permutation sector, matrix row and a representative assignment
of flavours in file order. All these indices start at one. Rows follow the
`qftgen` list, with the compiler tensor ID, parameter name, sign and factorial
prefactor, reality flag and conjugate orientation. The inverse swaps these
axes. To use the SU(2) × SU(2) example after generating `pair.json`, run

```python
import json
from pathlib import Path
from validation.autoeft.extended.coefficients import (
    block_map, to_parameters, from_parameters,
)

blocks = json.loads(Path("pair.json").read_text())["models"]["pair"]
block = next(b for b in blocks if len(b["bare"]) == 2)
print(block_map(block).bare)
params = to_parameters([block], [[1, 2]])
print(params)  # {'quartic_3': -12, 'quartic_4': -16}
print(from_parameters([block], params))  # [[1, 2]]
```

Here the AutoEFT contractions are $A_1=C_5+4C_6$ and $A_2=C_5$.
Thus the bare target coefficients are $(3,4)$. QFTGen multiplies both
quartic parameters by $-1/4$, yielding the parameter values above.

Use the complete block list for a model and one coefficient vector per
block to check all Hermitian conjugate pairs. `to_parameters` rejects
inconsistent pairs and nonreal values for real couplings. `from_parameters`
takes exactly the distinct parameters in the selected blocks. A subset can
only check the conjugate orientations it contains. Symbolic real parameters
must have real assumptions. The 295 entries include conjugate orientations
and are not 295 independent physical couplings.

## Conventions and boundaries

The [reader](../validation/autoeft/extended/tensors.py) uses AutoEFT 1.0.1
epsilon products and the rows of its permutation matrices. Each source
coefficient multiplies one such row evaluated at the listed flavour
assignment, with unit prefactor. No extra factorial or sum over equivalent
flavour assignments is included. Convert other conventions before using
these matrices.

- Epsilon has positive sign on ascending indices. Exterior powers have
  unit-norm antisymmetric components. Duals use the epsilon with the free
  indices first. Symmetric SU(2) powers use inverse square roots of binomial
  multiplicities. Doublet conjugates use epsilon on each index.
- The real SU(2) triplet uses the symmetric tensors formed by multiplying
  each anti-Hermitian defining generator by epsilon. This fixes a phase.
- A two-spinor epsilon in ascending slot order and its dotted partner denote
  the chosen bilinear and its adjoint. Exchange of two entire Weyl slots is
  symmetric. Dirac fields use the two left-handed labels DL and DRc.
- The comparison collects equal component monomials after assigning flavours.
  For symmetric flavour rows the representative indices are nondecreasing.
  For antisymmetric columns they are strictly increasing. Gauge factors
  are combined before identical-field exchange.

This source-checkout adapter covers the archived scalar cubic, quartic
and Yukawa sectors. It assumes their field names and representations.
It does not implement a general AutoEFT importer, mixed Young symmetry,
derivative or four-fermion basis changes, IBP, EOM or UV-to-EFT matching.
