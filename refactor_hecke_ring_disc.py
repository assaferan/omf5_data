"""
Rerun convert_weight_runs.py (precision 100, the 2026-12 sweep's file names) for one weight and level,
with add_coordinates_14_20.proved_factorization told the large prime factors found separately (for
example by ECM) and with no time limit, so that a Hecke-ring discriminant that did not factor in
FACTOR_SECONDS gets factored.  KNOWN_PRIMES is a json list of primes (as strings); each is proved prime.
PARI is told them too (addprimes), since nfinit factors the field discriminant again.

    sage -python refactor_hecke_ring_disc.py KNOWN_PRIMES.json WEIGHT RUNDIR WT0DIR OUTDIR N

The field records of OUTDIR/fields_K_J_N.json then replace those with hecke_ring_disc_factored false.
"""
import json, os, runpy, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import add_coordinates_14_20 as ac
from sage.all import ZZ

known = [ZZ(p) for p in json.load(open(sys.argv[1]))]
for p in known:
    assert p.is_prime(proof=True), p
orig = ac.proved_factorization
# tell PARI the large primes too, so that nfinit (which factors the field discriminant) finds them
ac.pari.addprimes([int(p) for p in known])

def proved_factorization(n, seconds=None):
    n = ZZ(n); fac = {}
    for p in known:
        while n % p == 0:
            n //= p; fac[p] = fac.get(p, 0) + 1
    rest, complete = orig(n, None) if n > 1 else ([], True)
    assert complete
    for p, e in rest:
        fac[ZZ(p)] = fac.get(ZZ(p), 0) + e
    return sorted((p, int(e)) for p, e in fac.items()), True

ac.proved_factorization = proved_factorization
weight, rundir, wt0, out, N = sys.argv[2:7]
os.makedirs(out, exist_ok=True)
sys.argv = ["convert_weight_runs.py", "--weight=" + weight, "--prec=100", "--pattern=%(N)d_%(k)d_%(j)d.out",
            "--level1=" + os.path.join(HERE, "level1_G.json"), rundir, wt0, out, N]
runpy.run_path(os.path.join(HERE, "convert_weight_runs.py"), run_name="__main__")
