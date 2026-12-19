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

OUT/k_j/levels.txt lists, on one line, the levels whose runs are complete: the main run and a
run at every prime dividing N, each linked to an existing file (a missing file is reported).
With LEVELS, a file of lines "k_j N N ..." (or "k,j N N ..."), it lists only those of them.

    python3 sweep_badp_dirs.py SWEEP OUT [LEVELS]
then, for each weight, from the lmfdb root:
    sage -python -m smf_lmfdb.db_tables.add_bad_primes --weight K,J --runs-full OUT/K_J/full
        --sweep1 OUT/K_J/sweep1 --sweep2 OUT/K_J/sweep2 --cases OUT/K_J/cases.json --types P,G
        $(cat OUT/K_J/levels.txt)
LEVELS should be the levels just loaded by add_paramodular_weights.py (in the 2026-12 load, the
sweep levels without stored forms: of (4,0) some of 151 <= N <= 359, of the other weights most
of their levels).  Without it levels.txt has every level of the sweep, also those whose forms
were loaded and converted before (the sweep has no level N <= 150 of (4,0)).

--types P,G and not G alone: the Saito-Kurokawa lifts (type P) that add_paramodular_weights.py
loads have no values at p | N (smf_lmfdb PR #70), and add_bad_primes.py fills them from the
classical form.  That conversion of the P orbits is not idempotent, so a level whose P orbits
add_bad_primes.py has already converted (for example (4,0) at N <= 150, or a level loaded before)
must not be passed with --types P,G: leave it out, or use --types G there.
"""
import json
import os
import sys
from collections import defaultdict


def read_levels(fname):
    """{(k, j): set of levels} from lines "k_j N N ..." or "k,j N N ..."."""
    out = {}
    with open(fname) as f:
        for line in f:
            w = line.split()
            if w:
                k, j = map(int, w[0].replace(',', '_').split('_'))
                out[(k, j)] = set(map(int, w[1:]))
    return out


def prime_divisors(N):
    ps, p = [], 2
    while N > 1:
        if N % p == 0:
            ps.append(p)
            while N % p == 0:
                N //= p
        p += 1
    return ps


def main(sweep, out, levels_file=None):
    wanted = read_levels(levels_file) if levels_file else None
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
        complete = []
        for (N, run), rc in sorted(runs.items()):
            if run != 'prec' or rc != 0:
                continue
            src = os.path.abspath(os.path.join(sweep, '%d_%d_%d.out' % (N, k, j)))
            link(src, os.path.join(base, 'full', '%d.dat' % N))
            nfull += 1
            have = [src] if os.path.exists(src) else []
            qs = []
            for (M, r), rc2 in sorted(runs.items()):
                if M != N or r == 'prec' or not r.startswith('p') or rc2 != 0:
                    continue
                q = int(r[1:])
                src = os.path.abspath(os.path.join(sweep, '%d_%d_%d_p%d.out' % (N, k, j, q)))
                link(src, os.path.join(base, 'sweep1', 'out', '%d.%d.dat' % (N, q)))
                lines.append('%d %d rc=0\n' % (N, q))
                if os.path.exists(src):
                    qs.append(q)
                else:
                    print('(%d, %d) N = %d: %s is missing' % (k, j, N, src))
            if not have:
                print('(%d, %d) N = %d: %s is missing' % (k, j, N, src))
            if have and set(qs) >= set(prime_divisors(N)) and (wanted is None or N in wanted.get((k, j), ())):
                complete.append(N)
        with open(os.path.join(base, 'sweep1', 'done.txt'), 'w') as f:
            f.writelines(lines)
        open(os.path.join(base, 'sweep2', 'done.txt'), 'w').close()
        with open(os.path.join(base, 'cases.json'), 'w') as f:
            json.dump({}, f)
        with open(os.path.join(base, 'levels.txt'), 'w') as f:
            f.write(' '.join(map(str, complete)) + '\n')
        print('(%d, %d): %d levels, %d bad-prime runs, %d levels in levels.txt'
              % (k, j, nfull, len(lines), len(complete)))


def link(src, dst):
    if os.path.lexists(dst):
        os.remove(dst)
    os.symlink(src, dst)


if __name__ == '__main__':
    main(*sys.argv[1:4])
