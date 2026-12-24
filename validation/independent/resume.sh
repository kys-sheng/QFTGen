#!/usr/bin/env bash
# Kill generation midway, resume with other worker/batch settings, compare with an uninterrupted run.
# Usage: bash validation/independent/resume.sh FRESH_OUTPUT_DIR
set -eu
cfg="$(cd "$(dirname "$0")" && pwd)/sm_plus_fields.yaml"
mkdir "$1"; cd "$1"
gen() { qftgen generate "$cfg" --count 80 --seed 3 "$@" >/dev/null 2>&1; }
gen --db one/x.sqlite --workers 1 --batch 32
setsid qftgen generate "$cfg" --count 80 --seed 3 --db two/x.sqlite --workers 2 --batch 4 >/dev/null 2>&1 &
pid=$!
rows() { python -c "import sqlite3;print(sqlite3.connect('two/x.sqlite').execute('select count(*) from models').fetchone()[0])" 2>/dev/null || echo 0; }
until [ "$(rows)" -ge 8 ]; do sleep 0.2; done
kill -9 -- -"$pid"; wait "$pid" 2>/dev/null || true
echo "rows when killed: $(rows)"
gen --db two/x.sqlite --workers 2 --batch 7 --resume
python - <<'P'
import sqlite3,sys
a,b=[sqlite3.connect(f'{d}/x.sqlite').execute('select * from models order by id').fetchall() for d in ('one','two')]
print('rows',len(a),len(b),'identical',a==b)
sys.exit(a!=b)
P
