"""Raised pairs (P, 1) for which the axis of V crosses the mirror of a root but no root is a hidden root
(22 December 2026).  They answer "no" to the question of Remark 13 of the note on the exponent one.

Search: base pairs (P_0, 2) of mass >= 1/2 in the family of two_exponents.py (degree 2..12, small height) with
tau <= bound, n = 2..nmax; the crossed roots of the raised lattice are predicted from the base lattice
(crossed_roots_raising.py) and the smallest cases are verified by the direct enumeration.

Usage: python no_hidden_root_examples.py [max_tau [nmax [max_rank_base]]]     (default 3.0 12 13)
"""
import collections
import sys
import time
from fractions import Fraction as Fr

import numpy as np
from flint import fmpz_poly

import reduction as R
from two_exponents import polys, mass
from exponent_one_checks import S_of, mass_general, expect, FAIL, outside_roots
from exponent_one_raising import S0_of
from crossed_roots_raising import base_roots, predicted, raised_pair, enumerate_raised, divide_in_order, omega


def details(P0, n, roots, idxs):
    P = raised_pair(P0, 2, n)
    eps, S1, S2 = polys(P)
    kind, cm = mass(P)
    t1 = R.largest_real_root(S1)
    t2 = R.largest_real_root(S2)
    ncross, nperp, found, nbad = enumerate_raised(P)
    print('   base pair P_0 = %s (ascending), m_0 = 2, mass c_0 = %s, n = %d' % (list(P0), mass_general(P0, 2), n))
    print('   raised polynomial P = %s (degree %d), tau = %.9f, (P, 2): tau_2 = %.9f, mass %s' % (P, len(P) - 1, t1, t2, cm))
    print('   direct enumeration in the lattice of (P, 2), rank %d: crossed roots %d, orthogonal to f %d, hidden roots %d, without (iii) %d'
          % (len(S1) - 1, ncross, nperp, sum(found.values()), nbad))
    S0 = S0_of(P0, 2)
    for i in idxs:
        r_ = roots[i]
        t = divide_in_order(r_['kappa'], omega(n), S0)
        h = t * fmpz_poly([-1] + [0] * (n - 1) + [1])
        print('   base root kappa = %s, <f,f> = %s; root of the raised lattice h = (z^n - 1) t, t = %s'
              % (r_['x'], r_['nf'], [int(x) for x in t.coeffs()]))
    return ncross, nperp, sum(found.values()), nbad


def main():
    max_tau = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    nmax = int(sys.argv[2]) if len(sys.argv) > 2 else 12
    max_rank = int(sys.argv[3]) if len(sys.argv) > 3 else 13
    t0 = time.time()
    stats = collections.Counter()
    cases = []
    for c, kind, cm in R.family():
        cm0 = mass_general(c, 2)
        if cm0 is None or cm0 < Fr(1, 2):
            continue
        eps, S1, S2 = polys(c)
        t2 = R.largest_real_root(S2)
        if t2 is None or t2 > max_tau:
            continue
        S0 = S0_of(c, 2)
        if S0.degree() > max_rank:
            continue
        try:
            L, S0, roots = base_roots(c, 2)
        except Exception as ex:
            stats['errors'] += 1
            continue
        stats['base pairs'] += 1
        stats['crossed roots of the base lattices'] += len(roots)
        stats['... without (c)'] += sum(1 for r_ in roots if not r_['c_ok'])
        for n in range(2, nmax + 1):
            idxs = predicted(S0, roots, n)
            stats['cases'] += 1
            if idxs:
                stats['cases with a crossed root'] += 1
                if not any(roots[i]['c_ok'] for i in idxs):
                    stats['cases with crossed roots and no hidden root'] += 1
                    cases.append((S0.degree() + n, t2, list(c), n, idxs, roots))
    print('family, tau <= %s, base rank <= %d, n <= %d: %s  (%.0f s)' % (max_tau, max_rank, nmax, dict(stats), time.time() - t0))
    cases.sort(key=lambda x: (x[0], x[1]))
    print('cases with crossed roots and no hidden root: %d; ranks: %s' % (len(cases), dict(sorted(collections.Counter(x[0] for x in cases).items()))))
    ok = 0
    for rank, t2, c, n, idxs, roots in cases[:6]:
        print('--- rank %d, tau = %.6f' % (rank, t2))
        ncross, nperp, nhid, nbad = details(c, n, roots, idxs)
        ok += (ncross == len(idxs) == nperp == nbad and nhid == 0)
    if cases:
        expect('the first cases are confirmed by the direct enumeration (crossed roots, none hidden)', ok, min(6, len(cases)))
    print('time: %.0f s' % (time.time() - t0))
    print('ALL CHECKS PASSED' if not FAIL else 'FAILED: %s' % FAIL)
    sys.exit(0 if not FAIL else 1)


if __name__ == '__main__':
    main()
