"""
omf5_data rows for the paramodular forms of weight (k, j) != (3, 0), from runs of omf5 with a
weight at precision 200:

    src/omf5 -genus=qf5plain.txt -disc=N -weight=a,b -prec=200 > RUNDIR/N_W.out

omf5's weight (a, b) gives the paramodular weight (k, j) = (a - b + 3, 2b), and W is a for
b = 0 and a,b otherwise: W = 1 is (4, 0), W = 1,1 is (3, 2), W = 2,1 is (4, 2).  omf5
normalizes T(p) and T(p,2) by p^a and p^(2a), so that the eigenvalues are algebraic integers
and the spinor Euler factor at a good prime is

    1 - T x + p (T2 + p^(2a) (p^2 + 1)) x^2 - p^(2a+3) T x^3 + p^(4a+6) x^4.

For each level N it writes OUTDIR/hecke_ev_K_J_N.dat, in the format of hecke_evs_3_0/data
(see the README), with one record per form of the run:

  - 'aut_rep_type' is omf5's type, except that a form of type G whose eigenvalues at the
    primes p not dividing N (T(p) for p < 200, T(p,2) for p^2 < 200) are those of a form
    of type G of a run of level M, M | N, M < N, gets 'O': it is an old form.  (They are
    compared by their characteristic polynomials: see signature().)
    So the forms of type G are the new non-lifts.
  - The Atkin-Lehner fields are the signs of the paramodular form: for p | N, the sign is
    e_p if p does not divide the conductor d of the spinor character of the form in the
    run, and -e_p if it does, e_p the Eichler invariant at p of the lattice (as for weight
    0, and for weights (a, b) by the functional equation).  e_p is read off the weight-0
    data: it is the sign at p of the constant form (T(p) = (p + 1)(p^2 + 1)), whose
    spinor character is trivial, in WT0DIR/hecke_ev_3_0_N.dat.
  - 'trace_lambda_p' and 'trace_lambda_p_square' are the traces of T(p), p < 100, and of
    T(p,2), p^2 < 200, with 'NULL' at p | N.
  - The new forms of type G of degree at most 20 get the Hecke ring (the order generated
    by these eigenvalues), its index in the ring of integers, nbound and the eigenvalue
    coordinates, as add_coordinates_14_20.orbit_data computes them; their field records
    (field_disc, its factorization, polredabs) go to OUTDIR/fields_K_J_N.json.
    The new forms of type G of larger degree get 'trace_lambda_p_squared' instead: the
    traces of T(p)^2 for p^2 < 200 ('NULL' at p | N), from which the loader gets the
    traces of T(p^2).

There is no run of level 1 (no lattice of discriminant 1), so an old form coming from
level 1 is not recognized: this needs S_{k,j}(Sp(4, Z)) = 0, which holds for (4, 0),
(3, 2) and (4, 2), and is checked against the database by the loader.

OUTDIR/summary_K_J.json has, for each level, the dimensions of the new forms of type G for
each Atkin-Lehner string, and the number of forms of each type.

    sage -python convert_weight_runs.py --weight=W [--prec=P] [--pattern=PAT] [--level1=FILE]
        RUNDIR WT0DIR OUTDIR N [N ...]

--prec (default 200) is the -prec of the runs. --pattern names a run file, with the fields
N, W, k, j (default '%(N)d_%(W)s.out'; the 2026-12 sweep writes '%(N)d_%(k)d_%(j)d.out').
--level1 is a json list of the forms of type G of level 1 stored in the database (label,
weight, dim, trace_lambda_p for p < 100): a form of type G of level N of the same weight,
dimension and traces at the primes p not dividing N is an old form from level 1 ('O').
Level 2 has no weight-0 data (its lattice, D5, is not in qf5db): its Eichler invariant is
e_2 = -1, as for every prime p in the set D of the genus.

Forms that omf5 prints with 'exact' False (-embeddings, degree > 20) are read through the
characteristic polynomials and the traces of T(p)^2 that omf5 prints, without their field.

The runs of hecke_evs_4_0 and hecke_evs_3_2 used omf5 855b651.
"""
import json
import os
import re
import sys
import time

from sage.all import PolynomialRing, QQ, NumberField, prime_divisors, prime_range, sage_eval

from add_coordinates_14_20 import orbit_data, KEYS

PREC = 200       # --prec
PATTERN = '%(N)d_%(W)s.out'
LEVEL1 = []
B = 100           # T(p) stored for p < B, as in hecke_evs_3_0
MAX_RING_DEGREE = 20


def load(fname):
    with open(fname) as f:
        text = f.read()
    return eval(re.sub(r'(\d)L', r'\1', text[text.index('{'):text.rindex('}') + 1]))


def weight_of(W):
    a, b = (int(x) for x in W.split(',')) if ',' in W else (int(W), 0)
    return a, b, a - b + 3, 2 * b


def run_forms(rundir, N, W):
    """
    [(d, type, field_poly coefficients, F, {p: T(p)}, {p: T(p,2)}, {N: signature}, extra)] of
    the run of level N.  The 7th entry caches signature(form, N) on the form itself.  For a
    form omf5 prints without its exact eigenvalues ('exact' False), F is None and the two
    dicts are empty; extra has the characteristic polynomials ('cp', 'cp2': {p: tuple}) and the
    traces of T(p)^2 ('trsq'), which omf5 prints for every form.
    """
    a, b, k, j = weight_of(W)
    fname = os.path.join(rundir, PATTERN % {'N': N, 'W': W, 'k': k, 'j': j})
    if not os.path.exists(fname) or os.path.getsize(fname) == 0:
        return None
    Qx = PolynomialRing(QQ, 'x')
    good = [p for p in prime_range(PREC) if N % p]
    good_sq = [p for p in prime_range(PREC) if N % p and p * p < PREC]
    out = []
    for d, fs in load(fname).items():
        for f in fs:
            c = f['field_poly'].split()
            assert int(c[0]) == len(c) - 1, (N, d, f['field_poly'])
            pol = Qx([int(x) for x in c[1:]])
            extra = {}
            if 'charpoly_p' in f:
                assert len(f['charpoly_p']) == len(good) and len(f['charpoly_p_square']) == len(good_sq), (N, d)
                extra = {'cp': {p: tuple(int(x) for x in cp) for p, cp in zip(good, f['charpoly_p'])},
                         'cp2': {p: tuple(int(x) for x in cp) for p, cp in zip(good_sq, f['charpoly_p_square'])},
                         'trsq': {p: int(t) for p, t in zip(good, f['trace_p_squared'])}}
            if f.get('exact', True) is False:
                assert extra and pol.degree() > MAX_RING_DEGREE, (N, d, pol.degree())
                out.append((int(d), f['aut_rep_type'], [int(x) for x in c[1:]], None, {}, {}, {}, extra))
                continue
            F = NumberField(pol, 'a')
            a = F.gen()
            assert len(f['lambda_p']) == len(good) and len(f['lambda_p_square']) == len(good_sq), (N, d)
            lp = {p: F(sage_eval(s, locals={'a': a})) for p, s in zip(good, f['lambda_p'])}
            lp2 = {p: F(sage_eval(s, locals={'a': a})) for p, s in zip(good_sq, f['lambda_p_square'])}
            out.append((int(d), f['aut_rep_type'], [int(x) for x in c[1:]], F, lp, lp2, {}, extra))
    return out


def degree(form):
    return len(form[2]) - 1


def trace_at(form, p):
    """The trace of T(p), p prime to the level."""
    F, lp, extra = form[3], form[4], form[7]
    if F is not None:
        return int(lp[p].trace())
    cp = extra['cp'][p]
    return -cp[-2]


def trace_sq_at(form, p):
    """The trace of T(p,2), p prime to the level, p^2 < PREC."""
    F, lp2, extra = form[3], form[5], form[7]
    if F is not None:
        return int(lp2[p].trace())
    return -extra['cp2'][p][-2]


def signature(form, N):
    """
    The characteristic polynomials of the eigenvalues at the primes not dividing N, and of
    T(q1) + 2 T(q2) + 3 T(q3) for the first three of them: equal for an old form and its
    source.  (Not the field_poly: omf5 takes the minimal polynomial of the first eigenvalue
    that generates the field, so it depends on which primes divide the level.)  A form
    without its field (omf5 -embeddings) has the charpolys omf5 prints and the traces of
    T(p)^2 in place of the combination; then both forms are compared that way.
    """
    _, _, _, F, lp, lp2, sigs, extra = form
    key = (N, F is None)
    if key not in sigs:
        if F is None:
            good = [p for p in sorted(extra['cp']) if N % p]
            sigs[key] = (tuple(extra['cp'][p] for p in good),
                         tuple(extra['cp2'][p] for p in sorted(extra['cp2']) if N % p),
                         tuple(extra['trsq'][p] for p in good))
        else:
            good = [p for p in sorted(lp) if N % p]
            comb = sum((i + 1) * lp[p] for i, p in enumerate(good[:3]))
            sigs[key] = (tuple(tuple(charpoly(lp[p]).list()) for p in good),
                         tuple(tuple(charpoly(lp2[p]).list()) for p in sorted(lp2) if N % p),
                         tuple(charpoly(comb).list()))
    return sigs[key]


def same_eigenvalues(f, g, N):
    """f and g have the same eigenvalues at the primes not dividing N (as Galois orbits)."""
    if degree(f) != degree(g):
        return False
    if f[3] is not None and g[3] is not None:
        return signature(f, N) == signature(g, N)
    # at least one without its field: the charpolys (omf5's, or PARI's) and the traces of T(p)^2
    def sig(h):
        if h[3] is None:
            return signature(h, N)
        good = [p for p in sorted(h[4]) if N % p]
        return (tuple(tuple(int(x) for x in charpoly(h[4][p]).list()) for p in good),
                tuple(tuple(int(x) for x in charpoly(h[5][p]).list()) for p in sorted(h[5]) if N % p),
                tuple(int((h[4][p]**2).trace()) for p in good))
    return sig(f) == sig(g)


def level1_old(form, N, k, j):
    """A form of level 1 (database) of weight (k, j) with the eigenvalues of form at p prime to N, or None."""
    ps = prime_range(B)
    for g in LEVEL1:
        if g['weight'] != [k, j] or g['dim'] != degree(form):
            continue
        if all(t is None or N % p == 0 or t == trace_at(form, p) for p, t in zip(ps, g['trace_lambda_p'])):
            return g['label']
    return None


def charpoly(x):
    """
    The characteristic polynomial of x, checked.  Above degree 25, Sage 10.3's
    x.charpoly() uses its matrix charpoly, which can return a wrong polynomial: on the
    43-orbits of weight (2, 1) at levels 73 and 146 it gave a different T(p) charpoly in
    about one process in three, at a different prime each time.  So PARI computes it here,
    and it must be m^e with m irreducible and m(x) = 0 (so m is the minimal polynomial of x),
    of the degree of the field of x.
    """
    c = x.charpoly(algorithm='pari')
    m = c.radical()
    assert c.degree() == x.parent().degree(), x
    assert m(x) == 0 and m.is_irreducible() and c == m**(c.degree() // m.degree()), x
    return c


def eichler_invariants(wt0dir, N):
    """{p: e_p}, from the sign of the constant form in the weight-0 data; e_2 = -1 at level 2 (D5)."""
    if N == 2:
        return {2: -1}
    with open(os.path.join(wt0dir, 'hecke_ev_3_0_%d.dat' % N)) as f:
        rows = eval(f.read())
    ps = prime_range(B)
    const = [r for r in rows if len(r['field_poly']) == 2 and
             all(t == 'NULL' or t == (p + 1) * (p * p + 1) for p, t in zip(ps, r['trace_lambda_p']))]
    assert len(const) == 1, "level %d: %d constant forms in the weight-0 data" % (N, len(const))
    return {p: (1 if s == '+' else -1) for p, s in zip(prime_divisors(N), const[0]['atkin_lehner_string'])}


def process(N, W, runs, wt0dir, outdir, summary):
    a, b, k, j = weight_of(W)
    forms = runs[N]
    e = eichler_invariants(wt0dir, N) if forms else {}
    ps, sq_ps = prime_range(B), [p for p in prime_range(PREC) if p * p < PREC]
    rows, records, dims, types = [], [], {}, {}
    for form in forms:
        d, typ, coeffs, F, lp, lp2, _, extra = form
        if typ == 'G':
            for M in sorted(runs):
                if M < N and N % M == 0 and runs[M] is not None:
                    if any(g[1] == 'G' and same_eigenvalues(form, g, N) for g in runs[M]):
                        typ = 'O'
                        break
        if typ == 'G' and level1_old(form, N, k, j):
            typ = 'O'
        al = [[int(p), e[p] * (-1 if d % p == 0 else 1)] for p in prime_divisors(N)]
        al_string = ''.join('+' if s == 1 else '-' for _, s in al)
        row = {'field_poly': coeffs, 'aut_rep_type': typ, 'atkin_lehner_eigenvals': al,
               'atkin_lehner_string': al_string,
               'trace_lambda_p': ['NULL' if N % p == 0 else trace_at(form, p) for p in ps],
               'trace_lambda_p_square': ['NULL' if N % p == 0 else trace_sq_at(form, p) for p in sq_ps]}
        if F is not None:
            lambda_p = ['NULL' if N % p == 0 else lp[p] for p in ps]
            lambda_p_square = ['NULL' if N % p == 0 else lp2[p] for p in sq_ps]
        if typ == 'G' and degree(form) > MAX_RING_DEGREE:
            # no coordinates: the traces of T(p)^2, which the trace of T(p^2) needs
            row['trace_lambda_p_squared'] = ['NULL' if N % p == 0 else
                                             (int((lp[p]**2).trace()) if F is not None else extra['trsq'][p])
                                             for p in sq_ps]
        if typ == 'G' and degree(form) <= MAX_RING_DEGREE:
            t0 = time.time()
            new, record = orbit_data(N, F, lambda_p, lambda_p_square)
            row.update(new)
            row = {key: row[key] for key in KEYS}
            records.append(dict({'level': N, 'field_poly': coeffs}, **record))
            print("level %d: G orbit of dimension %d, index %d, nbound %d (%.1fs)"
                  % (N, F.degree(), new['hecke_ring_index'], new['hecke_ring_generator_nbound'], time.time() - t0),
                  flush=True)
        if typ == 'G':
            dims[al_string] = dims.get(al_string, 0) + degree(form)
        types[typ] = types.get(typ, 0) + 1
        rows.append(row)
    with open(os.path.join(outdir, 'hecke_ev_%d_%d_%d.dat' % (k, j, N)), 'w') as f:
        f.write(str(rows) + '\n')
    with open(os.path.join(outdir, 'fields_%d_%d_%d.json' % (k, j, N)), 'w') as f:
        json.dump(records, f)
    summary[int(N)] = {'new_G_dims_by_AL': dims, 'types': types}


def main(args):
    global PREC, PATTERN, LEVEL1
    opts = {}
    while args and args[0].startswith('--'):
        key, _, val = args.pop(0)[2:].partition('=')
        opts[key] = val
    W = opts['weight']
    PREC = int(opts.get('prec', PREC))
    PATTERN = opts.get('pattern', PATTERN)
    if 'level1' in opts:
        with open(opts['level1']) as f:
            LEVEL1 = json.load(f)
    rundir, wt0dir, outdir = args[0:3]
    levels = [int(N) for N in args[3:]]
    a, b, k, j = weight_of(W)
    os.makedirs(outdir, exist_ok=True)
    # the runs of every divisor of every level, for the old forms
    need = sorted({M for N in levels for M in range(1, N + 1) if N % M == 0})
    runs = {M: run_forms(rundir, M, W) for M in need}
    summary_file = os.path.join(outdir, 'summary_%d_%d.json' % (k, j))
    summary = {}
    if os.path.exists(summary_file):
        with open(summary_file) as f:
            summary = {int(N): v for N, v in json.load(f).items()}
    for N in levels:
        if runs[N] is None:
            print("level %d: no run" % N, flush=True)
            continue
        missing = [M for M in need if M < N and N % M == 0 and runs[M] is None and M > 1]
        if missing:
            # an old form could come from a level without a run
            print("level %d: no run at the divisors %s, skipped" % (N, missing), flush=True)
            continue
        process(N, W, runs, wt0dir, outdir, summary)
        print("level %d:" % N, summary[N], flush=True)
    with open(summary_file, 'w') as f:
        json.dump(summary, f, sort_keys=True)


if __name__ == '__main__':
    main(sys.argv[1:])
