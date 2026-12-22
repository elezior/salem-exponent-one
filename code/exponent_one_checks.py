"""Tests and examples of the note "Salem's construction with exponent one: reflections hidden in the lattice of a
pair" (22 December 2026).

Notation of the note.  For a pair (P, 2) of mass c < 1/2: lattice in the basis alpha_n = V^n v_0, Gram matrix
psi(|i - j|), V = s_0 U.  A root rho = h(V) v_0 = sum h_i alpha_i:
   (a)  the axis of V crosses its mirror          (list: views_lib.crossing_roots, one period, up to sign)
   (b)  rho orthogonal to the fixed vector f      <=>  h(1) = 0
   (c)  <f_rho, f_rho> = N(b) - b(1)^2/(1 - 2c) <= 1,   b = h/(z - 1)
The series F = 1/2 + sum r_k x^k, r_0 = 1, r_1 = 0, r_(k+1) - 2 r_k + r_(k-1) = -<rho, V^k rho>, is written as
1/2 - x^m' P'/(x^m' P' + eps' P'^*) (exact rational reconstruction) and P' is tested.

Parts:
  1  the 22 known pairs (P, 2) of mass < 1/2 with tau_2 <= 33/25
  2  the family of the note on the exponents one and two (tau_1 <= 3)
  3  the lattices (Lambda_(P,2), U) of the pairs of the list of 576, rank <= RANK (default 30)
  4  the examples of the note
Every count quoted in the note is compared with the value computed here (EXPECT).

Usage: python exponent_one_checks.py [max_rank]
"""
import collections
import json
import os
import sys
import time
from decimal import Decimal as Dc
from fractions import Fraction as Fr

import numpy as np
from flint import fmpq, fmpq_mat, fmpz_poly

import reduction as R
import hidden_roots_axis as H
import views_lib as VL
from two_exponents import load_pairs, mass, polys, sdiv, pisot_root

HERE = os.path.dirname(os.path.abspath(__file__))
FAIL = []


def expect(name, got, want):
    ok = (got == want)
    print('   EXPECT %-66s %s  (computed %s)' % (name, 'ok' if ok else 'FAILED, expected %s' % (want,), got))
    if not ok:
        FAIL.append(name)


def salem_factor(S):
    """the irreducible factor of S (ascending integer coefficients) which is negative at 1"""
    c, fac = fmpz_poly([int(x) for x in S]).factor()
    out = [p for p, e in fac if int(p(1)) < 0]
    assert len(out) == 1, 'expected exactly one factor negative at 1'
    return out[0]


def S_of(Pp, m):
    e = 1 if Pp[0] > 0 else -1
    return R.padd([0] * m + list(Pp), [e * v for v in Pp[::-1]])


def mass_general(Pp, m):
    """mass at 1 of the pair (P', m'): 0 if eps = +1, 1/(2 (m - m_c)) if eps = -1; None if m <= m_c"""
    if Pp[0] > 0:
        return Fr(0)
    k = len(Pp) - 1
    mc = Fr(k) - 2 * Fr(sum(i * ci for i, ci in enumerate(Pp)), sum(Pp))
    if m <= mc:
        return None
    return 1 / (2 * (m - mc))


def divide_by_z_minus_one(cv):
    lo, hi = min(cv), max(cv)
    b = {}
    acc = 0
    for i in range(hi, lo, -1):
        acc += cv.get(i, 0)
        b[i - 1] = acc
    assert acc + cv.get(lo, 0) == 0
    return {i: x for i, x in b.items() if x}


def outside_roots(Pp):
    rts = np.roots([float(x) for x in Pp[::-1]])
    return sorted(rts[np.abs(rts) > 1 + 1e-7], key=lambda z: z.real)


def psi_of(c, N):
    eps, S1, S2 = polys(c)
    s = sdiv(S2, R.pmul([1, -1], S1), N)
    return [2] + [int(v) for v in s[1:]]


def study_pair(c, cm, stats, detail=None):
    """all the crossed roots of V for the pair (P, 2); returns the list of records"""
    L = H.build_V(c)
    r = L['r']
    assert L['isometry'] and L['det'] != 0 and L['null_err'] < 1e-40
    K = 6 * r + 60
    psi = psi_of(c, K + 2 * r + 10)
    tau = L['tau']
    eps, S1, S2 = polys(c)
    M = salem_factor(S1)
    Gd = L['Gd']
    gup = [sum(Gd[i][j] * L['up'][j] for j in range(r)) for i in range(r)]
    gum = [sum(Gd[i][j] * L['um'][j] for j in range(r)) for i in range(r)]
    # the axis does not cross the mirror of v_0 = alpha_0
    stats['pairs'] += 1
    stats['pairs with <v_0,u+><v_0,u-> > 0'] += bool(gup[0] * gum[0] > 0)
    cross, inside = VL.crossing_roots(L, 0.0)
    recs = []
    for t, x in cross:
        cv = {i: xi for i, xi in enumerate(x) if xi}
        stats['crossed roots'] += 1
        # criterion (ii): h(tau) h(1/tau) < 0
        ht = sum(Dc(v) * tau ** i for i, v in cv.items()); hti = sum(Dc(v) * tau ** (-i) for i, v in cv.items())
        stats['crossed roots with h(tau) h(1/tau) < 0'] += bool(ht * hti < 0)
        rec = dict(root=sorted(cv.items()), perp=(sum(x) == 0))
        if sum(x) != 0:
            stats['crossed roots not orthogonal to f'] += 1
            recs.append(rec)
            continue
        stats['crossed roots orthogonal to f'] += 1
        b = divide_by_z_minus_one(cv)
        Nb = sum(bi * bj * psi[abs(i - j)] for i, bi in b.items() for j, bj in b.items())
        b1 = sum(b.values())
        nrm = Fr(Nb) - Fr(b1 * b1) / (1 - 2 * cm)
        phi = [sum(ci * cj * psi[abs(k + j - i)] for i, ci in cv.items() for j, cj in cv.items()) for k in range(K + 1)]
        assert phi[0] == 2
        ok, m, Pp, info = H.pair_from_sequence(phi, K)
        is_pair = bool(ok and m >= 2)
        rec.update(n=nrm, m=m, Pp=Pp, pair=is_pair, Nb=Nb, b1=b1)
        if nrm <= 1:
            stats['roots with (iii)'] += 1
        else:
            stats['roots without (iii)'] += 1
        stats['agreement: (iii) exactly when P\' is a Pisot polynomial and m\' >= 2'] += ((nrm <= 1) == is_pair)
        if is_pair:
            Sp = fmpz_poly([int(v) for v in S_of(Pp, m)])
            q, rem = divmod(Sp, M)
            same = (rem == 0)
            stats['pairs found'] += 1
            stats['pairs found, same number (exact)'] += same
            stats['m\' = %d' % m] += 1
            mg = mass_general(Pp, m)
            stats['mass of (P\', m\') = (1 - n)/2 (exact)'] += (mg is not None and mg == (1 - nrm) / 2)
            rec.update(same=same, mass=mg)
        else:
            out = outside_roots(Pp) if Pp else []
            real = all(abs(z.imag) < 1e-9 for z in out)
            t1 = float(tau)
            shape = (len(out) == 2 and real and out[0].real < t1 < out[1].real)
            stats['roots without pair: P\' has exactly two roots outside, real, one on each side of tau_1'] += shape
            rec.update(outside=[complex(z) for z in out])
        recs.append(rec)
    return L, psi, recs


def part1():
    print('=== Part 1: the 22 known pairs (P, 2) of mass < 1/2 with tau_2 <= 33/25', flush=True)
    pairs = [c for c, th in load_pairs()]
    n576 = len(pairs)
    for name in ('engineC_m2_13over10_131over100.json', 'engineC_m2_131over100_33over25.json'):
        pairs += [list(P) for P in json.load(open(os.path.join(HERE, 'out', name)))['inside']]
    stats = collections.Counter()
    rows = []
    lehmer = [1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1]
    for idx, c in enumerate(pairs):
        kind, cm = mass(c)
        if cm is None or cm >= Fr(1, 2):
            continue
        f = R.coeffs_f1(c, 400)
        zero = [n for n in range(2, 401) if f[n] == 0]
        L, psi, recs = study_pair(c, cm, stats)
        eps, S1, S2 = polys(c)
        M = salem_factor(S1)
        is_lehmer = (list(map(int, M.coeffs())) == lehmer)
        found = set((r_['m'], tuple(r_['Pp'])) for r_ in recs if r_.get('pair'))
        low_ok = None
        if zero:
            n = zero[0]
            low = R.lower(c, nmax=400)
            K = 6 * L['r'] + 60
            phi = [2 * psi[k] - psi[k + n] - psi[abs(k - n)] for k in range(K + 1)]
            ok, m, Pp, info = H.pair_from_sequence(phi, K)
            low_ok = bool(ok and low['all'] and (m, Pp) == (low['m'], low['Pp']) and (m, tuple(Pp)) in found)
            stats['pairs with a vanishing coefficient'] += 1
            stats['... the pair of the level lowering = pair of alpha_0 - alpha_n, and it is among the pairs found'] += low_ok
        ms = collections.Counter(r_['m'] for r_ in recs if r_.get('pair'))
        rows.append(dict(idx=idx, new=(idx >= n576), deg=len(c) - 1, mass=cm, tau1=float(L['tau']), tau2=R.largest_real_root(S2),
                         lehmer=is_lehmer, n=(zero[0] if zero else None), roots=len(recs), ms=dict(sorted(ms.items())),
                         distinct=len(found), P=c))
        stats['pairs with tau_1 = Lehmer\'s number (exact)'] += is_lehmer
    for r_ in rows:
        print('   deg P %2d  c = %-5s tau_2 = %.6f  tau_1 = %.6f%s  first n with f_n = 0: %-4s crossed roots: %2d  m\' (number of roots): %s  distinct pairs: %d'
              % (r_['deg'], r_['mass'], r_['tau2'], r_['tau1'], ' (Lehmer)' if r_['lehmer'] else '         ', r_['n'], r_['roots'], r_['ms'], r_['distinct']))
    print('  ', dict(stats))
    expect('pairs of mass < 1/2', stats['pairs'], 22)
    expect('the axis of V does not cross the mirror of v_0', stats['pairs with <v_0,u+><v_0,u-> > 0'], 22)
    expect('crossed roots in one period', stats['crossed roots'], 145)
    expect('min and max number of crossed roots of a pair', (min(r_['roots'] for r_ in rows), max(r_['roots'] for r_ in rows)), (1, 12))
    expect('crossed roots with h(tau_1) h(1/tau_1) < 0', stats['crossed roots with h(tau) h(1/tau) < 0'], 145)
    expect('crossed roots orthogonal to f', stats['crossed roots orthogonal to f'], 145)
    expect('roots with (iii)', stats['roots with (iii)'], 145)
    expect('pairs found, same number (exact)', stats['pairs found, same number (exact)'], 145)
    expect('mass formula (all m\')', stats['mass of (P\', m\') = (1 - n)/2 (exact)'], 145)
    expect('exponents m\'', {k: v for k, v in stats.items() if k.startswith('m\' = ')},
           {"m' = 2": 114, "m' = 3": 11, "m' = 4": 10, "m' = 8": 8, "m' = 7": 1, "m' = 9": 1})
    expect('pairs with tau_1 = Lehmer\'s number', stats['pairs with tau_1 = Lehmer\'s number (exact)'], 13)
    expect('pairs with a vanishing coefficient f_n(P,1), 2 <= n <= 400', stats['pairs with a vanishing coefficient'], 19)
    expect('level lowering recovered', stats['... the pair of the level lowering = pair of alpha_0 - alpha_n, and it is among the pairs found'], 19)
    expect('pairs without vanishing coefficient: (deg P, roots, Lehmer)', sorted((r_['deg'], r_['roots'], r_['lehmer']) for r_ in rows if r_['n'] is None),
           [(17, 1, True), (18, 10, True), (19, 10, True)])
    return rows


def part2(max_tau=3.0):
    print('=== Part 2: the family (degree 2..12, heights 40,9,5,4,3,2,2,1,1,1,1), pairs (P,2) of mass < 1/2 with tau_1 <= %s' % max_tau, flush=True)
    stats = collections.Counter()
    rows = []
    nfam = 0
    for c, kind, cm in R.family():
        if kind != 'C':
            continue
        nfam += 1
        eps, S1, S2 = polys(c)
        t1 = R.largest_real_root(S1)
        if t1 is None or t1 > max_tau:
            continue
        f = R.coeffs_f1(c, 400)
        van60 = any(f[n] == 0 for n in range(2, 61))
        van400 = any(f[n] == 0 for n in range(2, 401))
        L, psi, recs = study_pair(c, cm, stats)
        good = [r_ for r_ in recs if r_.get('pair') and r_.get('same')]
        bad = [r_ for r_ in recs if r_['perp'] and not r_.get('pair')]
        notperp = [r_ for r_ in recs if not r_['perp']]
        rows.append(dict(P=c, tau1=t1, van60=van60, van400=van400, n_cross=len(recs), good=len(good), bad=len(bad), notperp=len(notperp),
                         M=tuple(map(int, salem_factor(S1).coeffs()))))
    print('  ', dict(stats))
    expect('pairs of mass < 1/2 in the family', nfam, 5491)
    expect('pairs with tau_1 <= 3', len(rows), 2975)
    expect('the axis of V does not cross the mirror of v_0', stats['pairs with <v_0,u+><v_0,u-> > 0'], 2975)
    expect('crossed roots in one period', stats['crossed roots'], 1265)
    expect('crossed roots with h(tau_1) h(1/tau_1) < 0', stats['crossed roots with h(tau) h(1/tau) < 0'], 1265)
    expect('crossed roots orthogonal to f', stats['crossed roots orthogonal to f'], 1221)
    expect('crossed roots not orthogonal to f', stats['crossed roots not orthogonal to f'], 44)
    expect('roots with (iii)', stats['roots with (iii)'], 1180)
    expect('roots without (iii)', stats['roots without (iii)'], 41)
    expect('agreement', stats['agreement: (iii) exactly when P\' is a Pisot polynomial and m\' >= 2'], 1221)
    expect('pairs found, same number (exact)', stats['pairs found, same number (exact)'], 1180)
    expect('mass formula (all m\')', stats['mass of (P\', m\') = (1 - n)/2 (exact)'], 1180)
    expect('roots without pair: two real roots of P\' outside, on each side of tau_1',
           stats['roots without pair: P\' has exactly two roots outside, real, one on each side of tau_1'], 41)
    print('   exponents m\':', {k: v for k, v in sorted(stats.items()) if k.startswith('m\' = ')})
    hidden = [r_ for r_ in rows if r_['good'] > 0]
    expect('pairs with a root as in Theorem 3', len(hidden), 544)
    expect('... with a vanishing coefficient f_n, 2 <= n <= 60', sum(r_['van60'] for r_ in hidden), 435)
    expect('... with no vanishing coefficient for 2 <= n <= 400', sum(not r_['van400'] for r_ in hidden), 109)
    expect('pairs with a vanishing coefficient (n <= 400) and no such root', sum(1 for r_ in rows if r_['van400'] and r_['good'] == 0), 0)
    expect('pairs with a vanishing coefficient, 2 <= n <= 60 / 2 <= n <= 400', (sum(r_['van60'] for r_ in rows), sum(r_['van400'] for r_ in rows)), (435, 435))
    nohid = [r_ for r_ in rows if r_['good'] == 0]
    expect('pairs without such a root', len(nohid), 2431)
    print('   pairs without such a root: no crossed root at all: %d; only crossed roots without (iii) or not orthogonal to f: %d'
          % (sum(1 for r_ in nohid if r_['n_cross'] == 0), sum(1 for r_ in nohid if r_['n_cross'] > 0)))
    print('   pairs with a crossed root not orthogonal to f: %d; pairs with a crossed root orthogonal to f without (iii): %d'
          % (sum(1 for r_ in rows if r_['notperp'] > 0), sum(1 for r_ in rows if r_['bad'] > 0)))
    new = sorted((r_ for r_ in hidden if not r_['van400']), key=lambda r_: r_['tau1'])
    print('   the 109 pairs: degrees', dict(sorted(collections.Counter(len(r_['P']) - 1 for r_ in new).items())))
    print('   smallest tau_1 among the 109:', [round(r_['tau1'], 6) for r_ in new[:6]])
    m0 = new[0]['M']
    for r_ in new:
        if r_['M'] == m0:
            print('      P (ascending) =', r_['P'], ' tau_1 = %.9f' % r_['tau1'], ' minimal polynomial of tau_1:', list(r_['M']))
    nohid.sort(key=lambda r_: r_['tau1'])
    print('   smallest tau_1 among the pairs without such a root: %.9f, for %d pairs; same minimal polynomial as above: %s; an example: P = %s'
          % (nohid[0]['tau1'], sum(1 for r_ in nohid if r_['M'] == nohid[0]['M']), nohid[0]['M'] == m0, nohid[0]['P']))
    return rows


def norm_f(L, x):
    r = L['r']
    U = L['U']; G = L['G']
    A = fmpq_mat(r, r, [fmpq(int(U[i, j]) - (1 if i == j else 0)) for i in range(r) for j in range(r)])
    b = fmpq_mat(r, 1, [fmpq(int(v)) for v in x])
    f = A.solve(b)
    fl = [Fr(int(f[i, 0].p), int(f[i, 0].q)) for i in range(r)]
    return sum(fl[i] * int(G[i, j]) * fl[j] for i in range(r) for j in range(r))


def part3(max_rank=30):
    print('=== Part 3: the lattices (Lambda_(P,2), U) of the 576 pairs, rank <= %d' % max_rank, flush=True)
    stats = collections.Counter()
    for idx, (c, th) in enumerate(load_pairs()):
        L = VL.build(c, 2)
        if L['r'] > max_rank:
            stats['pairs skipped (rank)'] += 1
            continue
        stats['pairs'] += 1
        r = L['r']; G = L['G']; U = L['U']
        eps, S1, S2 = polys(c)
        M = salem_factor(S2)
        cross, inside = VL.crossing_roots(L, 0.0)
        K = 6 * r + 60
        tau = float(L['tau'])
        for t, x in cross:
            stats['crossed roots'] += 1
            v = [int(a) for a in x]
            phi = []
            w = v[:]
            Gx = [sum(int(G[i, j]) * v[j] for j in range(r)) for i in range(r)]
            for k in range(K + 1):
                phi.append(sum(Gx[i] * w[i] for i in range(r)))
                w = [sum(int(U[i, j]) * w[j] for j in range(r)) for i in range(r)]
            n = norm_f(L, v)
            ok, m, Pp, info = H.pair_from_sequence(phi, K)
            is_pair = bool(ok and m >= 2)
            stats['agreement: (c) exactly when P\' is a Pisot polynomial and m\' >= 2'] += ((n <= 1) == is_pair)
            if n <= 1:
                stats['roots with (c)'] += 1
            else:
                stats['roots without (c)'] += 1
            if is_pair:
                q, rem = divmod(fmpz_poly([int(a) for a in S_of(Pp, m)]), M)
                stats['pairs found, same number (exact)'] += (rem == 0)
                stats['m\' = %d' % m] += 1
                mg = mass_general(Pp, m)
                stats['mass of (P\', m\') = (1 - n)/2 (exact)'] += (mg is not None and mg == (1 - n) / 2)
                if Pp == list(c) and m == 2:
                    stats['roots which give the pair (P, 2) itself'] += 1
            else:
                out = outside_roots(Pp) if Pp else []
                real = all(abs(z.imag) < 1e-9 for z in out)
                stats['roots without pair: P\' has exactly two roots outside, real, one on each side of tau'] += (
                    len(out) == 2 and real and out[0].real < tau < out[1].real)
    print('  ', dict(stats))
    if max_rank == 30:
        expect('pairs of rank <= 30', stats['pairs'], 538)
        expect('crossed roots in one period', stats['crossed roots'], 2040)
        expect('roots with (c)', stats['roots with (c)'], 1874)
        expect('roots without (c)', stats['roots without (c)'], 166)
        expect('agreement', stats['agreement: (c) exactly when P\' is a Pisot polynomial and m\' >= 2'], 2040)
        expect('pairs found, same number (exact)', stats['pairs found, same number (exact)'], 1874)
        expect('mass formula (all m\')', stats['mass of (P\', m\') = (1 - n)/2 (exact)'], 1874)
        expect('exponents m\'', {k: v for k, v in stats.items() if k.startswith('m\' = ')},
               {"m' = 2": 1707, "m' = 3": 85, "m' = 4": 34, "m' = 5": 6, "m' = 6": 8, "m' = 7": 8, "m' = 8": 9, "m' = 9": 3,
                "m' = 10": 6, "m' = 11": 4, "m' = 12": 4})
        expect('roots without pair: two real roots of P\' outside, on each side of tau',
               stats['roots without pair: P\' has exactly two roots outside, real, one on each side of tau'], 166)


def part4():
    print('=== Part 4: the examples of the note', flush=True)
    # Example with P of degree 19
    c = [-1, -2, -2, -1, 0, 1, 2, 2, 1, 1, 2, 2, 1, 0, -1, -2, -3, -2, 0, 1]
    kind, cm = mass(c)
    eps, S1, S2 = polys(c)
    stats = collections.Counter()
    L, psi, recs = study_pair(c, cm, stats)
    tau = L['tau']
    print('   P of degree 19: mass of (P,2) = %s, tau_2 = %.6f, tau_1 = %.9f, minimal polynomial of tau_1: %s'
          % (cm, R.largest_real_root(S2), float(tau), list(map(int, salem_factor(S1).coeffs()))))
    print('   psi(1..22) =', psi[1:23])
    f = R.coeffs_f1(c, 400)
    expect('degree 19: mass', cm, Fr(1, 22))
    expect('degree 19: psi(1..22)', psi[1:23], [0, 0, 0, 0, 0, 0, 0, -1, -1, 0, -1, -2, -2, -3, -4, -4, -5, -6, -8, -8, -11, -13])
    expect('degree 19: no vanishing coefficient f_n, 2 <= n <= 400', any(f[n] == 0 for n in range(2, 401)), False)
    h = {0: 1, 1: -1, 10: -1, 21: 1}
    Nh = sum(a * b_ * psi[abs(i - j)] for i, a in h.items() for j, b_ in h.items())
    b = divide_by_z_minus_one(h)
    Nb = sum(a * b_ * psi[abs(i - j)] for i, a in b.items() for j, b_ in b.items())
    b1 = sum(b.values())
    ht = sum(Dc(v) * tau ** i for i, v in h.items()) * sum(Dc(v) * tau ** (-i) for i, v in h.items())
    K = 6 * L['r'] + 60
    phi = [sum(ci * cj * psi[abs(k + j - i)] for i, ci in h.items() for j, cj in h.items()) for k in range(K + 1)]
    ok, m, Pp, info = H.pair_from_sequence(phi, K)
    print('   h = 1 - z - z^10 + z^21: N(h) = %d, b = %s, b(1) = %d, N(b) = %d, 1 + b(1)^2/(1-2c) = %s, h(tau)h(1/tau) = %.6f'
          % (Nh, sorted(b.items()), b1, Nb, 1 + Fr(b1 * b1) / (1 - 2 * cm), float(ht)))
    print('   pair: m\' = %s, P\' (ascending) = %s, mass = %s, Pisot: %s' % (m, Pp, mass_general(Pp, m), bool(ok)))
    expect('degree 19: N(h), b(1), N(b)', (Nh, b1, Nb), (2, 10, 100))
    expect('degree 19: pair', (m, Pp, mass_general(Pp, m), bool(ok)), (3, [-1, -2, -2, -2, -2, -2, -1, 0, 1], Fr(11, 2), True))
    expect('degree 19: number of the pair = tau_1 (exact)', divmod(fmpz_poly(S_of(Pp, m)), salem_factor(S1))[1] == 0, True)
    ms = collections.Counter(r_['m'] for r_ in recs if r_.get('pair'))
    distinct = len(set((r_['m'], tuple(r_['Pp'])) for r_ in recs if r_.get('pair')))
    print('   crossed roots in one period: %d, all orthogonal to f: %s, all with (iii): %s, exponents m\': %s, distinct pairs: %d'
          % (len(recs), all(r_['perp'] for r_ in recs), all(r_.get('n', 2) <= 1 for r_ in recs), dict(sorted(ms.items())), distinct))
    expect('degree 19: roots, exponents', (len(recs), dict(sorted(ms.items()))), (10, {2: 7, 3: 1, 4: 1, 8: 1}))
    for r_ in recs:
        print('      root %s  <f_rho,f_rho> = %s  m\' = %s  P\' = %s' % (r_['root'], r_.get('n'), r_.get('m'), r_.get('Pp')))
    # Example with P of degree 5
    c = [1, -3, 1, 3, -4, 1]
    kind, cm = mass(c)
    eps, S1, S2 = polys(c)
    stats = collections.Counter()
    L, psi, recs = study_pair(c, cm, stats)
    print('   P = z^5 - 4z^4 + 3z^3 + z^2 - 3z + 1: mass %s, tau_2 = %.9f, tau_1 = %.9f, psi(1..6) = %s'
          % (cm, R.largest_real_root(S2), float(L['tau']), psi[1:7]))
    for r_ in recs:
        if r_['perp']:
            print('      root %s  <f_rho,f_rho> = %s  m\' = %s  P\' = %s  pair: %s  roots of P\' outside the unit circle: %s'
                  % (r_['root'], r_['n'], r_['m'], r_['Pp'], r_['pair'], [round(z.real, 4) for z in r_.get('outside', [])] if not r_['pair'] else '-'))
        else:
            print('      root %s  not orthogonal to f' % (r_['root'],))
    expect('degree 5: crossed roots (pairs, orthogonal to f without (iii), not orthogonal to f)',
           (sum(1 for r_ in recs if r_.get('pair')), sum(1 for r_ in recs if r_['perp'] and not r_.get('pair')), sum(1 for r_ in recs if not r_['perp'])),
           (3, 3, 2))
    expect('degree 5: norms <f_rho,f_rho> of the roots without (iii)', sorted(str(r_['n']) for r_ in recs if r_['perp'] and not r_.get('pair')), ['2', '3', '3'])


def main():
    max_rank = int(sys.argv[1]) if len(sys.argv) > 1 else 30
    t0 = time.time()
    rows1 = part1()
    part2()
    part3(max_rank)
    part4()
    print('total: 145 + 1221 + 2040 = %d roots with (a) and (b)' % (145 + 1221 + 2040))
    print('time: %.0f s' % (time.time() - t0))
    print('ALL CHECKS PASSED' if not FAIL else 'FAILED: %s' % FAIL)
    sys.exit(0 if not FAIL else 1)


if __name__ == '__main__':
    main()
