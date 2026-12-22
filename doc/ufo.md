# Export UFO models and check the physics limitations

[Documentation](README.md) · Run commands from the repository root.

## Physics scope of the UFO

- By default, gauge and matter multiplets are expanded into components. All color
  attributes equal 1 and the UFO electric charge metadata is 0 because
  there is no distinguished electromagnetic factor. Charges enter the
  generator matrices and the couplings. No automatic color averages or
  sums over multiplet components. No native QCD or parton-shower treatment.
- The unbroken kinetic terms use anti-Hermitian generators and incoming
  momenta. With R the generator, the vector-scalar-scalar rule in the order
  (V,phi*,phi) is g R_ij (p2-p3). The seagull coefficient is
  -i g_a g_b {R_a,R_b}_ij. For vectorlike matter the fermion vertex is
  -g R_ij gamma^mu. VVV and VVVV use the explicit structure constants in
  the chosen trace normalization. The NP order is 1 for cubic and 2 for
  quartic vertices, a bookkeeping convention only.
- FFS, FFV, VSS, VVSS, VVV, VVVV, SSS, SSSS are supported. Widths are
  zero. No ghosts, loops, broken-phase rotations or external massive
  vectors. Models without interactions yield an empty vertex list.
- The exporter uses real nonnegative diagonal masses in a chosen phase
  convention. For a canonical scalar mass tensor the mass-squared
  parameter maps to M**2. A canonical fermion mass maps to M. General
  phases are not rotated through the Yukawas. This selects a parameter
  subspace. Mixing matrices are not diagonalized. Without --diagonal
  export stops on terms needing removal. With it, noncanonical quadratic
  tensors, off-diagonal masses, tadpoles and Abelian mixing coefficients
  are fixed to zero. Inspect manifest.json before using a package.
- Charge-conserving Dirac pairs with matching component dimensions remain
  Dirac. Where fermion flow cannot be paired consistently the connected
  fields are represented as separate Majorana embeddings of the left Weyl
  slots. Each uses the left current and its charge-conjugated right current.
  This changes particle labels and may make a Dirac mass an off-diagonal
  term. The manifest lists retained Dirac fields. Chiral and Majorana
  models in particular still need consumer-specific validation.
- manifest.json maps particle labels back to slot components (zero based),
  records each vertex's Lorentz coefficients and contributions by parameter
  or kinetic source, and records the external parameter map. Complex
  interactions use real and im_ external parameters. The QFTGEN card has
  illustrative values only. Keep the symbolic JSON as the source model.
- A guard limits distinct vertex leg lists to 100000 by default. Change
  with --max-vertices. Exact tensor limits apply separately. No constraints
  on anomaly cancellation, vacuum stability or phenomenology are imposed.

## Optional native SU(3) color export

In each command the value of --color
is the name of one SU(3) gauge factor in the YAML file.

    qftgen examples/native.yaml --ufo MyTriplets --color C --diagonal -o triplets.json
    qftgen examples/native_octet.yaml --ufo MyOctets --color C -o octets.json
    python3 check_color.py /path/to/MG5_aMC/bin/mg5_aMC

Python users can pass color="C" to export_ufo. The database config accepts
a top-level color key for UFO generation, and extract --ufo accepts --color.
Use the same factor name in every family using that setting.
The default remains component export. Other gauge factors are expanded.
The recognized bases are singlets, defining triplets, conjugate triplets
and the real adjoint. Triplet fermions require vectorlike conserved Dirac
flow. Unsupported color structures or failed reconstruction stop the export.
The exporter starts with the existing component vertices. It checks every
color coefficient against an exact basis before emitting compact vertices.
Consequently --max-vertices applies BEFORE compression. This release does
not remove the 12-field model's component bottleneck. Default particle IDs
are synthetic. This does not assign PDFs or SM shower settings.
The UFO T generators have trace normalization 1/2. With the package's
trace-one anti-Hermitian basis A the external triplet-first tensor is
T = -i transpose(A)/sqrt(2). The native coupling magnitude is sqrt(2)
times the corresponding g parameter. In manifest.json, component_map
records each original name's packed name and zero-based index. Native term
keys contain the color-table offset and Lorentz name. Individual summand
source tracking is available in the component export.
