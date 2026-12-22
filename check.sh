#!/bin/sh
# Re-proves inequality (P) for all 16 certificates with two programs and recomputes the table. python3 with numpy and python-flint; J = parallel jobs.
cd "$(dirname "$0")/code" || exit 1; PY=${PY:-python3}; J=${J:-4}; T=$(mktemp -d); export OMP_NUM_THREADS=1
for i in 1 2 3 4 5 6 7 8 9 10 11 12 13 14; do for k in 0 1 2 3 4 5; do echo "P$i $k 6 12"; done; done > "$T/jobs"
for c in C8 C9; do for k in 0 1 2 3 4 5; do echo "$c $k 6 7"; done; done >> "$T/jobs"
xargs -P "$J" -L1 sh -c "$PY -I verify_arb.py ../cert/\$0.json \$1 \$2 > $T/A_\$0_\$1 2>&1; $PY -I verify_interval.py ../cert/\$0.json \$1 \$2 \$3 > $T/B_\$0_\$1 2>&1" < "$T/jobs"
n=$(wc -l < "$T/jobs" | tr -d ' '); a=$(cat "$T"/A_* | grep -c '^part.*PASS'); b=$(cat "$T"/B_* | grep -c '^B part.*PASS'); f=$(cat "$T"/A_* "$T"/B_* | grep -c FAIL)
echo "program A: $a/$n parts proved; program B: $b/$n parts proved; failures: $f"
$PY -I table.py > "$T/table.csv" && cmp "$T/table.csv" ../tables/elements.csv && echo "table reproduced"
[ "$a" = "$n" ] && [ "$b" = "$n" ] && [ "$f" = 0 ]
