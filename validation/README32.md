# Reproduce the 22 numerical checks

Install QFTGen from the repository root and NumPy. Use Bash, GNU Fortran and make. Set MG
to an absolute executable path for MadGraph (tested with 3.8.1).
Run from the root of the extracted archive in a path without spaces.

    mkdir run20 run2
    cp reg32/*.py run20/
    cp highmg/*.py run2/
    cd run20
    for i in {1..18} 20; do python build.py "$MG" "$i" || exit 1; done
    python cross.py "$MG"
    python ward.py 5 6 7 9 10 11 {14..18}
    python test.py {1..20}
    python aux.py
    python summary.py
    cd ../run2
    for i in 21 22; do python build.py "$MG" "$i" || exit 1; done
    python ward.py 21 22
    python test.py 21 22

B01 through B20 repeat v0.3.1. B21 and B22 are complex scalars in the
SU(2) quartet and SU(3) sextet, respectively. A global phase symmetry
preserves scalar number. The first particle component and antiparticle
annihilate to two copies of gauge component zero. For Sym^k of the
fundamental, the diagonal element of -T0^2 on this state is k/2. The
scalar QED expression therefore takes the squared group factor k^2/4.
Tested k=3 and 2, respectively. This tests that channel only. The older
gauge comparisons share generator data with QFTGen.

The validation32.csv file records selected squared matrix elements,
including identical-state divisors, at beam energy 500 and matter mass 100
in GeV. The Ward residual is the square root of the squared-amplitude ratio
after replacing one external vector polarization with p/500. No Ward test
applies when ward_legs is zero. The normalizations and coefficient overrides
are in the test scripts. The new cases have two Ward checks per point.
Thresholds are 1e-6 for relative error, 1e-8 for scaling and Ward residuals.
The auxiliary strong-coupling check is repeated for B01 through B20 only.
The generated UFO package metadata retains the 0.3.0 exporter format version.
