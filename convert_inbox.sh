#!/bin/bash
# The variant of convert_sweep.sh that converted the 2026-12 omf5 sweep for this repo: the same
# conversion, but the levels of each weight come from a list instead of from done.txt.
#
#   ./convert_inbox.sh SWEEP WT0DIR OUT [K_J ...]
#
# SWEEP: the sweep's directory (N_k_j.out, done.txt); WT0DIR: hecke_evs_3_0/data; OUT gets one
# hecke_evs_K_J folder per weight.  LEVELS_FILE (default ~/omf5_conv/inbox_levels.txt) has one
# line "K_J N1 N2 ..." per weight; the 2026-12 list was the squarefree levels N >= 2 in the box
# N(2K+J-3)^2(J+1)^2 <= 9000 whose runs had finished (for (4,0), only N > 150).
# convert_weight_runs.py skips a level when the run of a proper divisor M > 1 is missing.
# Weights default to all weights in done.txt.
set -e
SWEEP=$1; WT0=$2; OUT=$3; shift 3
LEVELS_FILE=${LEVELS_FILE:-$HOME/omf5_conv/inbox_levels.txt}
HERE=$(cd "$(dirname "$0")" && pwd)
if [ $# -eq 0 ]; then
    set -- $(awk '$4 == "prec" && $5 == 0 {print $2 "_" $3}' "$SWEEP/done.txt" | sort -u -t_ -k1,1n -k2,2n)
fi
for KJ in "$@"; do
    K=${KJ%_*}; J=${KJ#*_}
    A=$((K - 3 + J / 2)); B=$((J / 2))
    if [ $B -eq 0 ]; then W=$A; else W=$A,$B; fi
    LEVELS=$(awk -v w=${K}_${J} '$1 == w {$1=""; print}' "$LEVELS_FILE")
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
