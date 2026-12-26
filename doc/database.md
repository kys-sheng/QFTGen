# Generate and query SQLite datasets

[Documentation](README.md) · Run commands from the repository root.

## Generate a database

Python 3.10+ in an activated virtual environment. From the extracted folder:

    python3 -m pip install -e .
    qftgen --version
    qftgen generate configs/production.yaml --plan
    qftgen generate configs/production.yaml --db my.sqlite --count 1000 --workers 4 --seed 12345
    qftgen stats my.sqlite
    qftgen extract my.sqlite 107 my107 --ufo --diagonal
    qftgen generate configs/production.yaml --db my.sqlite --count 200000 --workers 8 --seed 12345 --resume

Use a fresh extraction directory. Start a fresh database for 0.8.1. Resume databases created with earlier versions using the original version of QFTGen.
The target is the total accepted count. A fresh database also works with
--resume. A changed configuration, version or seed is refused for an existing
dataset. Workers and batch size may change. One writer per database, local
storage recommended. Use --batch 128 for 64 workers, since the batch size
bounds concurrency. The default batch is 32 and the default worker count is 1.

Each worker builds a complete symbolic model. The coordinator commits results
in candidate order. A SQLite transaction includes the batch and cursor, so a
crash can lose the current batch but should not duplicate committed rows.
Unrecoverable errors stop the batch. Oversized candidates are recorded in
skipped. A finite space exhausted below target gives exit status 2. Use
--unique to count distinct specifications without running the compiler.
It keeps one digest per unique specification in memory and can take time.

The supplied production space is an example, biased toward fermions and
Abelian factors. It includes a smaller set of pure non-Abelian and gauge-free
models. It is not a uniform sample of physical theories. Select the pools
and generation ranges for your scientific objective before starting a large
run. No phenomenological selection is made. Neither the 200k run nor arbitrary
user-specified spaces have been validated end to end.

## How to specify the search

    qftgen generate configs/small.yaml --db trial.sqlite --workers 2
    qftgen extract trial.sqlite 1 trial1

- families is a concatenation of finite subspaces. Each family has the
  usual gauge_groups and global_symmetries, optional fixed fields and zero
  or more independently selected pools. A family without pools is one model.
  All supported single-model field declarations can be used. Generated
  field names are X0, X1, etc. Reserve these names for fields. Input field
  names are ignored. The same option may appear multiple times and the
  generations key remains available. Top-level limits apply to all families.
- Each pool chooses an unordered multiset with replacement from options.
  choose: [minimum, maximum] includes both endpoints. A family is the
  Cartesian product of its pools. The small example includes a Z2 charge,
  repeated SU(2) factors, G2, and single and multiple fields.
- mode: exhaustive visits the space in canonical enumeration order, with
  optional --count. mode: random requires --count and uses a reproducible
  seeded permutation of the candidate indexes without replacement. This
  is not independent sampling or a proof of statistical uniformity.
- The fingerprint removes names, field order, equivalent generation
  expansion, common representation aliases and permutations of identical
  group factors. It partitions equal factors by representation inventory
  before permuting ties. Identical columns are skipped. The worst case
  remains factorial for distinct tied columns.
- `charge_basis: fixed` (default) retains charge normalization. With
  `charge_basis: primitive`, the structural key also removes an independent
  rational scale and overall sign for each U(1) charge column, including
  both Dirac chiralities. It clears denominators and divides by the gcd.
  Use this only when compensating gauge-coupling changes are allowed
  and no fixed charge lattice or hypercharge convention is required.
  Stored model inputs keep their original charges. This option changes
  which models survive deduplication. Use a fresh database.
- Neither setting quotients by general Abelian basis changes, field
  rotations or physical dualities. Distinct keys may yield equivalent
  physics. See [symbolic pp signatures](collider.md) for a separate
  classification by possible final states.
- anomalies: 'off' is the default. report records perturbative cubic and
  gravitational gauge trace violations, require excludes detected failures.
  The check uses symmetrized traces with anti-Hermitian generators and
  spectator multiplicities. It excludes global and discrete anomalies.
- ufo: 'off' defers UFO export. report embeds a compressed UFO when possible
  and retains symbolic results on handled export errors. require accepts only
  successful Python-checked exports. Set diagonal: true to allow the
  [UFO restrictions](ufo.md). max_vertices defaults to 100000.
  Eager export costs additional storage and runs an isolated interpreter
  per model. The Python check does not run MadGraph.
- The sibling .qftgen-cache directory holds compressed, checksummed exact
  matrices and tensor bases, with process-local memory reuse. Change it with
  --cache-dir PATH. Removing it between runs only loses acceleration.
  Custom matrices are validated on input. Reuse trusted databases and caches.

## Read the data

Use SQLite directly or the extract command. IDs start at 1. Candidate
indexes start at 0. The run table stores configuration and cursor.
skipped contains candidate, reason and detail. models includes gauge,
fields (multiplets), operators, real_parameters, anomaly, ufo_status,
fingerprint, spec, lagrangian, checks and ufo. The latter is a ZIP blob
or NULL. Extraction writes the stored ZIP if available. --ufo regenerates
a fresh package from the symbolic data and requires its own --diagonal flag
where necessary. JSON retains the contraction data in the selected format.
For full generator matrices or ordered tensors, recompile the extracted
input with --build or --relations.

    import sqlite3, json, zlib
    db = sqlite3.connect("my.sqlite")
    for i, blob in db.execute("SELECT id,lagrangian FROM models WHERE operators >= 10 LIMIT 5"):
        data = json.loads(zlib.decompress(blob))
        print(i, data["counts"], data["operators"][0].get("tensor",data["operators"][0].get("products")))
    db.close()

The pilot and example data are separate from the software release. The
included validation scripts and validation32.csv refer to the earlier v0.3.2
physics tests.
