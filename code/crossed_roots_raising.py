"""The crossed roots of a raised pair come from the base lattice (22 December 2026).

Statement tested (base pair (P_0, m_0), m_0 >= 2, of mass c_0 >= 1/2; n >= 2; (P, 1) the raised pair; Lambda the
lattice of (P, 2) with V; Lambda_0 = Z[z]/(S0) the lattice of (P_0, m_0) with U_0 = multiplication by z;
omega_n = 1 + z + ... + z^(n-1)):

   the roots of Lambda crossed by the axis of V  <->  the roots kappa of Lambda_0 crossed by the axis of U_0 which
   lie in omega_n Lambda_0,                          by   kappa = omega_n t  |->  (z^n - 1) t ;
   such a root is a hidden root of (P, 1) exactly when kappa satisfies (c) in Lambda_0.

Part A: the pair (z^3 - z - 1, 8) (Lambda_0 of rank 10, P = P_k): the ten crossed roots, their norms, the values
        of n for which omega_n divides them; comparison with the direct enumeration of exponent_one_raising.py.
Part B: other base pairs (m_0 = 2, from the list of 576): prediction against direct enumeration, and a search for
        a raised pair with crossed roots and no hidden root.

Usage: python crossed_roots_raising.py [nmax_A [nmax_B [rank_B]]]      (default 400 40 26)
"""
import collections
import sys
import time
from fractions import Fraction as Fr

from flint import fmpq_poly, fmpz_poly

import reduction as R
import hidden_roots_axis as H
import views_lib as VL
from two_exponents import load_pairs, polys, sdiv, pisot_root
from exponent_one_checks import S_of, mass_general, norm_f, expect, FAIL
from exponent_one_raising import S0_of, series_of_pair, pair_from_series

LEHMER = [1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1]


def omega(n):
    return fmpz_poly([1] * n)


def divide_in_order(kappa, w, S):
    """t with w t = kappa modulo S (integer polynomials, S monic), or None.  kappa, w: fmpz_poly; S: fmpz_poly."""
    kappa = kappa % S
    w = w % S
    d = w.gcd(S)
    if d.degree() > 0:
        if d[d.degree()] < 0:
            d = -d
        q, r = divmod(kappa, d)
        if r != 0:
            return None
        S2, r2 = divmod(S, d)
        w2, r3 = divmod(w, d)
        assert r2 == 0 and r3 == 0
        if S2.degree() == 0:
            return q
        return divide_in_order(q, w2, S2)
    g, u, v = fmpq_poly(w).xgcd(fmpq_poly(S))
    u = u / g[0]
    t = (fmpq_poly(kappa) * u) % fmpq_poly(S)
    cs = [Fr(int(x.p), int(x.q)) for x in t.coeffs()]
    if any(c.denominator != 1 for c in cs):
        return None
    return fmpz_poly([int(c) for c in cs])


def base_roots(P0, m0):
    """crossed roots of (Lambda_0, U_0) in one period: list of dict(kappa, c_ok, pair, norm)"""
    L = VL.build(P0, m0)
    r = L['r']; G = L['G']; U = L['U']
    S0 = S0_of(P0, m0)
    assert S0.degree() == r
    cross, inside = VL.crossing_roots(L, 0.0)
    K = 6 * r + 60
    out = []
    for t, x in cross:
        v = [int(a) for a in x]
        phi = []
        w = v[:]
        Gx = [sum(int(G[i, j]) * v[j] for j in range(r)) for i in range(r)]
        for k in range(K + 1):
            phi.append(sum(Gx[i] * w[i] for i in range(r)))
            w = [sum(int(U[i, j]) * w[j] for j in range(r)) for i in range(r)]
        nf = norm_f(L, v)
        ok, m, Pp, info = H.pair_from_sequence(phi, K)
        kap = fmpz_poly(v)
        out.append(dict(kappa=kap, x=v, c_ok=(nf <= 1), nf=nf, pair=((m, tuple(Pp)) if ok and m >= 2 else None),
                        norm=abs(int(kap.resultant(S0)))))
    return L, S0, out


def predicted(S0, roots, n):
    """indices of the base roots divisible by omega_n in Z[z]/(S0)"""
    w = omega(n)
    return [i for i, rt in enumerate(roots) if divide_in_order(rt['kappa'], w, S0) is not None]


def raised_pair(P0, m0, n):
    S0 = S0_of(P0, m0)
    K = 6 * (S0.degree() + n) + 80
    f0 = series_of_pair(P0, m0, K + 4)
    f = [1] + [f0[j] - (1 if j % n else 0) for j in range(1, K + 4)]
    rec = pair_from_series(f, K)
    assert rec is not None and rec[0] == 1 and rec[2] and rec[3]
    return rec[1]


def enumerate_raised(P):
    """crossed roots of (Lambda_(P,2), V) in one period: (number, number orthogonal to f, pairs found (Counter))"""
    eps, S1, S2 = polys(P)
    L = H.build_V(P)
    rr = L['r']
    KK = 6 * rr + 60
    s = sdiv(S2, R.pmul([1, -1], S1), KK + 2 * rr + 10)
    psi = [2] + [int(v) for v in s[1:]]
    cross, inside = VL.crossing_roots(L, 0.0)
    found = collections.Counter()
    nperp = 0
    nbad = 0
    for t, x in cross:
        if sum(x) != 0:
            continue
        nperp += 1
        cv = {i: xi for i, xi in enumerate(x) if xi}
        phi = [sum(ci * cj * psi[abs(k + j - i)] for i, ci in cv.items() for j, cj in cv.items()) for k in range(KK + 1)]
        ok, mm, Pp, info = H.pair_from_sequence(phi, KK)
        if ok and mm >= 2:
            found[(mm, tuple(Pp))] += 1
        else:
            nbad += 1
    return len(cross), nperp, found, nbad


def part_A(nmax):
    print('=== Part A: the base pair (z^3 - z - 1, 8) and the polynomials P_k', flush=True)
    P0 = [-1, -1, 0, 1]; m0 = 8
    L, S0, roots = base_roots(P0, m0)
    expect('S0 is Lehmer\'s polynomial', [int(x) for x in S0.coeffs()], LEHMER)
    expect('determinant of Lambda_0 (even unimodular of signature (9,1))', (abs(L['det']), L['r']), (1, 10))
    expect('crossed roots of (Lambda_0, U_0) in one period, all with (c)', (len(roots), all(r_['c_ok'] and r_['pair'] for r_ in roots)), (10, True))
    for i, r_ in enumerate(roots):
        print('   kappa_%d = %-34s |N(kappa)| = %-5d <f,f> = %-4s pair: m\' = %d, P\' = %s'
              % (i, [int(x) for x in r_['kappa'].coeffs()], r_['norm'], r_['nf'], r_['pair'][0], list(r_['pair'][1])))
    # seven of the ten roots are omega_1, ..., omega_7 up to powers of z (<omega_j, omega_j> = 2 - 2 f0_j = 2, j <= 7)
    zinv = (-(S0 - 1)) // fmpz_poly([0, 1])
    assert (zinv * fmpz_poly([0, 1])) % S0 == 1
    seen = {}
    for j in range(1, 9):
        for i in range(-40, 41):
            w = (omega(j) * (fmpz_poly([0, 1]) ** i if i >= 0 else zinv ** (-i))) % S0
            for idx_, r_ in enumerate(roots):
                if w == r_['kappa'] or w == -r_['kappa']:
                    seen[j] = (idx_, i)
    print('   omega_j = +-z^i kappa:', {j: 'kappa_%d (i = %d)' % (v[0], -v[1]) for j, v in sorted(seen.items())})
    expect('omega_1, ..., omega_7 are among the ten roots (up to powers of z), omega_8 is not', sorted(seen), [1, 2, 3, 4, 5, 6, 7])
    expect('nine roots are units of Z[z]/(L), the tenth is z omega_4 (norm 9)',
           (sorted(r_['norm'] for r_ in roots), [int(x) for x in roots[seen[4][0]]['kappa'].coeffs()] if 4 in seen else None, roots[seen[4][0]]['norm'] if 4 in seen else None),
           ([1] * 9 + [9], [0, 1, 1, 1, 1], 9))
    counts = {}
    which = {}
    for n in range(2, nmax + 1):
        idx = predicted(S0, roots, n)
        counts[n] = len(idx)
        which[n] = idx
    dist = collections.Counter(counts.values())
    print('   number of crossed roots predicted for 2 <= n <= %d: %s' % (nmax, dict(sorted(dist.items()))))
    for c in sorted(dist):
        if c:
            ns = [n for n in counts if counts[n] == c]
            print('      %2d roots: n = %s' % (c, ns))
    one = sorted(set(tuple(which[n]) for n in counts if counts[n] == 1))
    print('   the root which remains when there is one:', [(i, roots[i]['pair']) for (i,) in one])
    # comparison with the direct enumeration (lattice of (P_k, 2), rank k + 1 = n + 10 <= 48)
    Lp = fmpz_poly(LEHMER); z = fmpz_poly([0, 1])
    Cp = z * fmpz_poly([1, 1]) * fmpz_poly([1, 1, 1]) * fmpz_poly([1, 0, 0, 0, 0, -1])
    agree = 0; total = 0
    for n in range(2, 39):
        zP = z ** n * Lp + (z ** n - 1) * Cp
        Pk = [int(x) for x in zP.coeffs()][1:]
        ncross, nperp, found, nbad = enumerate_raised(Pk)
        pred_pairs = sorted(roots[i]['pair'] for i in which[n])
        total += 1
        agree += (ncross == counts[n] == nperp and sorted(found.elements()) == pred_pairs and nbad == 0)
    expect('prediction = direct enumeration for 2 <= n <= 38 (number of roots and pairs)', agree, total)
    return counts


def part_B(nmax, max_rank):
    print('=== Part B: base pairs (P_0, 2) of mass >= 1/2 from the list of 576, 2 <= n <= %d' % nmax, flush=True)
    stats = collections.Counter()
    t0 = time.time()
    examples = []
    for idx, (c, th) in enumerate(load_pairs()):
        cm = mass_general(c, 2)
        if cm is None or cm < Fr(1, 2):
            continue
        S0 = S0_of(c, 2)
        if S0.degree() > 22:
            stats['base pairs skipped (rank > 22)'] += 1
            continue
        L, S0, roots = base_roots(c, 2)
        stats['base pairs'] += 1
        stats['crossed roots of the base lattices'] += len(roots)
        stats['... without (c)'] += sum(1 for r_ in roots if not r_['c_ok'])
        for n in range(2, nmax + 1):
            idxs = predicted(S0, roots, n)
            good = [i for i in idxs if roots[i]['c_ok']]
            stats['cases (base pair, n)'] += 1
            if idxs:
                stats['cases with a crossed root predicted'] += 1
                if not good:
                    stats['cases with crossed roots and NO hidden root predicted'] += 1
                    examples.append((idx, c, n, [(roots[i]['x'], str(roots[i]['nf'])) for i in idxs]))
            if S0.degree() + n <= max_rank:
                P = raised_pair(c, 2, n)
                ncross, nperp, found, nbad = enumerate_raised(P)
                stats['enumerations'] += 1
                pred_pairs = sorted(roots[i]['pair'] for i in good)
                ok = (ncross == len(idxs) == nperp and sorted(found.elements()) == pred_pairs and nbad == len(idxs) - len(good))
                stats['enumeration = prediction'] += ok
                if not ok:
                    print('   MISMATCH base pair %d %s n = %d: enumerated %d (perp %d, pairs %d, bad %d), predicted %d (good %d)'
                          % (idx, c, n, ncross, nperp, sum(found.values()), nbad, len(idxs), len(good)))
    for k, v in stats.items():
        print('   %-66s %d' % (k, v))
    print('   (%.0f s)' % (time.time() - t0))
    expect('enumeration = prediction in all the cases enumerated', stats['enumeration = prediction'], stats['enumerations'])
    for e in examples[:12]:
        print('   EXAMPLE crossed roots but no hidden root: base pair %d, P_0 = %s, n = %d, roots (coordinates, <f,f>): %s' % (e[0], e[1], e[2], e[3][:3]))
    return examples


def main():
    nA = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    nB = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    rB = int(sys.argv[3]) if len(sys.argv) > 3 else 26
    t0 = time.time()
    part_A(nA)
    ex = part_B(nB, rB)
    print('raised pairs with crossed roots and no hidden root (predicted): %d' % len(ex))
    print('time: %.0f s' % (time.time() - t0))
    print('ALL CHECKS PASSED' if not FAIL else 'FAILED: %s' % FAIL)
    sys.exit(0 if not FAIL else 1)


if __name__ == '__main__':
    main()
