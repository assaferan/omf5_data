#!/bin/bash
# Convert every weight of the 2026-12 omf5 sweep into omf5_data folders hecke_evs_K_J
# (data/hecke_ev_K_J_N.dat, fields.json, summary_K_J.json), with convert_weight_runs.py.
#
#   ./convert_sweep.sh SWEEP WT0DIR OUT [K_J ...]
#
# SWEEP: the sweep's directory (N_k_j.out, done.txt); WT0DIR: hecke_evs_3_0/data; OUT gets one
# hecke_evs_K_J folder per weight.  Only the levels whose main run finished (rc 0) are converted;
# convert_weight_runs.py skips a level when the run of a proper divisor M > 1 is missing.
# Weights default to all weights in done.txt.
set -e
SWEEP=$1; WT0=$2; OUT=$3; shift 3
HERE=$(cd "$(dirname "$0")" && pwd)
if [ $# -eq 0 ]; then
    set -- $(awk '$4 == "prec" && $5 == 0 {print $2 "_" $3}' "$SWEEP/done.txt" | sort -u -t_ -k1,1n -k2,2n)
fi
for KJ in "$@"; do
    K=${KJ%_*}; J=${KJ#*_}
    A=$((K - 3 + J / 2)); B=$((J / 2))
    if [ $B -eq 0 ]; then W=$A; else W=$A,$B; fi
    LEVELS=$(awk -v k=$K -v j=$J '$2 == k && $3 == j && $4 == "prec" && $5 == 0 {print $1}' "$SWEEP/done.txt" | sort -n | tr '\n' ' ')
    D=$OUT/hecke_evs_${K}_${J}
    mkdir -p $D/data
    echo "== ($K, $J) = omf5 weight $W: levels $LEVELS"
    sage -python "$HERE/convert_weight_runs.py" --weight=$W --prec=100 "--pattern=%(N)d_%(k)d_%(j)d.out" \
        --level1="$HERE/level1_G.json" "$SWEEP" "$WT0" $D/data $LEVELS > $D/convert.log 2>&1
    mv $D/data/fields_*.json $D/data/summary_*.json $D/ 2>/dev/null || true
    python3 - "$D" <<'EOF'
import glob, json, os, sys
d = sys.argv[1]
recs = []
for f in sorted(glob.glob(os.path.join(d, 'fields_*_*_*.json'))):
    recs += json.load(open(f))
json.dump(recs, open(os.path.join(d, 'fields.json'), 'w'))
for f in glob.glob(os.path.join(d, 'fields_*_*_*.json')):
    os.remove(f)
EOF
    grep -c "^level .*: {" $D/convert.log | sed "s/^/   converted levels: /"
    grep "skipped\|no run\|Error\|Traceback" $D/convert.log | head -5 || true
done
