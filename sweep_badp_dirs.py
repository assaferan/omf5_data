"""
Lay out the omf5 runs of the 2026-12 weight sweep for smf_lmfdb's add_bad_primes.py.

The sweep (omf5 -prec=100 -embeddings, then -p=q -embeddings for each q | N) writes, in SWEEP,
N_k_j.out (the run at the good primes), N_k_j_pq.out (the run at q) and done.txt, with
lines "N k j run rc seconds maxrss_kb", run being 'prec' or 'pq'.  add_bad_primes.py reads,
for one weight:
  --runs-full DIR:  DIR/N.dat, the run at the good primes (identifies the orbits);
  --sweep1 DIR:     DIR/out/N.q.dat, the run at q, and DIR/done.txt with lines "N q rc=0".
It matches the forms of the two runs by their position, and checks that their field
polynomials agree.

For each weight (k, j) with a finished run this makes OUT/k_j/{full,sweep1/out} with symbolic
links to the sweep's files, and OUT/k_j/sweep1/done.txt, OUT/k_j/sweep2/done.txt (empty)
and OUT/k_j/cases.json ({}: every level is squarefree, so every p || N is case 1).  Only
runs with rc 0 are linked, and a level's -p runs only if its main run finished.

    python3 sweep_badp_dirs.py SWEEP OUT
then, for each weight, from the lmfdb root:
    sage -python -m smf_lmfdb.db_tables.add_bad_primes --weight K,J --runs-full OUT/K_J/full
        --sweep1 OUT/K_J/sweep1 --sweep2 OUT/K_J/sweep2 --cases OUT/K_J/cases.json --types P,G [N ...]
--types P,G and not G alone: the Saito-Kurokawa lifts (type P) that add_paramodular_weights.py
loads have no values at p | N (smf_lmfdb PR #70), and add_bad_primes.py fills them from the
classical form.  --types G is only for a level whose P orbits add_bad_primes.py has already
converted, since that conversion is not idempotent.  Pass the levels (the in-box ones) to
leave the other levels of the weight alone.
"""
import json
import os
import sys
from collections import defaultdict


def main(sweep, out):
    done = defaultdict(dict)          # (k, j) -> {(N, run): rc}
    with open(os.path.join(sweep, 'done.txt')) as f:
        for line in f:
            N, k, j, run, rc = line.split()[:5]
            done[(int(k), int(j))][(int(N), run)] = int(rc)
    for (k, j), runs in sorted(done.items()):
        base = os.path.join(out, '%d_%d' % (k, j))
        for d in ('full', os.path.join('sweep1', 'out'), 'sweep2'):
            os.makedirs(os.path.join(base, d), exist_ok=True)
        lines = []
        nfull = 0
        for (N, run), rc in sorted(runs.items()):
            if run != 'prec' or rc != 0:
                continue
            src = os.path.abspath(os.path.join(sweep, '%d_%d_%d.out' % (N, k, j)))
            link(src, os.path.join(base, 'full', '%d.dat' % N))
            nfull += 1
            for (M, r), rc2 in sorted(runs.items()):
                if M != N or r == 'prec' or not r.startswith('p') or rc2 != 0:
                    continue
                q = int(r[1:])
                src = os.path.abspath(os.path.join(sweep, '%d_%d_%d_p%d.out' % (N, k, j, q)))
                link(src, os.path.join(base, 'sweep1', 'out', '%d.%d.dat' % (N, q)))
                lines.append('%d %d rc=0\n' % (N, q))
        with open(os.path.join(base, 'sweep1', 'done.txt'), 'w') as f:
            f.writelines(lines)
        open(os.path.join(base, 'sweep2', 'done.txt'), 'w').close()
        with open(os.path.join(base, 'cases.json'), 'w') as f:
            json.dump({}, f)
        print('(%d, %d): %d levels, %d bad-prime runs' % (k, j, nfull, len(lines)))


def link(src, dst):
    if os.path.lexists(dst):
        os.remove(dst)
    os.symlink(src, dst)


if __name__ == '__main__':
    main(*sys.argv[1:3])
