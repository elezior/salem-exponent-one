"""Raising a pair of level one, and the hidden root which undoes it (22 December 2026).
Tests of the proposition on raising of the note "Salem's construction with exponent one".

Let (P_0, m_0), m_0 >= 2, produce tau, with function F_0 = 1/2 + sum f0_j x^j, mass c_0 at 1 and polynomial S0
(S0 = S_(m_0) / (z - 1) if eps = -1, S_(m_0) if eps = +1).  For n >= 2 with c_0 >= 1/2 - 1/(2n):
  (a)  F = F_0 - sum_{j >= 1, n does not divide j} x^j is the function of a pair (P, 1), |P(0)| = 1, which
       produces tau;
  (b)  in the lattice of (P, 2), with alpha_j = V^j v_0: if h = h(z) is congruent to z - 1 modulo S0 and to 0 modulo
       z^n - 1, then rho = sum h_j alpha_j satisfies <rho, V^j rho> = phi_0(j) (the sequence of (P_0, m_0)), and
       conditions (i), (ii), (iii); h exists exactly when Res(S0, 1 + z + ... + z^(n-1)) = +-1.

Part A: base pairs taken from the list of 576 pairs (P_0, 2) and the three pairs with m_0 = 3, 4, 8 which give
        Lehmer's number; n = 2..6.
Part B: the family z P_k = z^n L + (z^n - 1) C, n = k - 9, C = z (z + 1)(z^2 + z + 1)(1 - z^5): this is (a) for
        (P_0, m_0) = (z^3 - z - 1, 8).

Usage: python exponent_one_raising.py [kmax [enum_rank]]     (default 56 48: identities for 11 <= k <= kmax, the
       crossed roots are enumerated for the lattices of rank k + 1 <= enum_rank)
"""
import collections
import sys
import time
from decimal import Decimal as Dc
from fractions import Fraction as Fr

import numpy as np
from flint import fmpq_poly, fmpz_mat, fmpz_poly

import reduction as R
import hidden_roots_axis as H
import views_lib as VL
from two_exponents import load_pairs, mass, polys, sdiv, pisot_root
from exponent_one_checks import salem_factor, S_of, mass_general, divide_by_z_minus_one, expect, FAIL

LEHMER = [1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1]
ENUM_RANK = 48          # the crossed roots are enumerated for the lattices of rank k + 1 <= ENUM_RANK


def series_of_pair(P0, m0, N):
    """f_1..f_N of F_(P0,m0) = 1/2 - x^m P/S_m (list with index 0 unused = 1)"""
    S = S_of(P0, m0)
    g = sdiv([0] * m0 + list(P0), S, N)
    return [1] + [-int(g[j]) for j in range(1, N + 1)]


def pair_from_series(f, K):
    """f[1..K] = coefficients of F - 1/2  ->  (m, P, eps consistent, P Pisot)"""
    ser = [Fr(0)] + [Fr(x) for x in f[1:K]]
    C = H.berlekamp_massey(ser)
    d = len(C) - 1
    if 2 * d + 4 > K:
        return None
    num = [sum(C[j] * ser[n - j] for j in range(0, min(n, d) + 1)) for n in range(d + 1)]
    if any(x.denominator != 1 for x in C) or any(x.denominator != 1 for x in num):
        return None
    D = [int(x) for x in C]; Nn = [int(x) for x in num]
    while len(Nn) > 1 and Nn[-1] == 0:
        Nn.pop()
    m = next(i for i, x in enumerate(Nn) if x != 0)
    lead = Nn[-1]
    if abs(lead) != 1:
        return None
    epsp = -lead
    Pp = [-epsp * x for x in Nn[m:]]
    S = S_of(Pp, m)
    Dfull = [epsp * x for x in D] + [0] * (len(S) - len(D))
    consistent = ((1 if Pp[0] > 0 else -1) == epsp) and (S == Dfull[:len(S)])
    return m, Pp, consistent, (pisot_root(Pp) is not None)


def S0_of(P0, m0):
    S = fmpz_poly([int(x) for x in S_of(P0, m0)])
    if P0[0] < 0:
        q, rem = divmod(S, fmpz_poly([-1, 1]))
        assert rem == 0
        S = q
    return S


def resultant_with_cyclic(S0, n):
    """Res(S0, z^n - 1) up to sign = det(C^n - 1), C the companion matrix of the monic polynomial S0"""
    c = [int(x) for x in S0.coeffs()]
    r = len(c) - 1
    if c[r] < 0:
        c = [-x for x in c]
    assert c[r] == 1
    Cm = fmpz_mat(r, r, [0] * (r * r))
    for i in range(r - 1):
        Cm[i + 1, i] = 1
    for i in range(r):
        Cm[i, r - 1] = -c[i]
    M = Cm ** n
    for i in range(r):
        M[i, i] = M[i, i] - 1
    return int(M.det())


def resultant_with_omega(S0, n):
    """|Res(S0, 1 + z + ... + z^(n-1))| = |Res(S0, z^n - 1)| / |S0(1)|"""
    a = abs(resultant_with_cyclic(S0, n)); b = abs(int(S0(1)))
    assert b != 0 and a % b == 0
    return a // b


def crt_root(S0, n):
    """h = (z^n - 1) t with h = z - 1 modulo S0, or None if z^n - 1 is not invertible modulo S0 over Z"""
    a = fmpq_poly([-1] + [0] * (n - 1) + [1])
    b = fmpq_poly([int(x) for x in S0.coeffs()])
    g, u, v = a.xgcd(b)
    if g.degree() != 0:
        return None
    u = u / g[0]
    t = (fmpq_poly([-1, 1]) * u) % b
    if any(Fr(int(x.p), int(x.q)).denominator != 1 for x in t.coeffs()):
        return None
    h = fmpz_poly([int(x.p) for x in t.coeffs()]) * fmpz_poly([-1] + [0] * (n - 1) + [1])
    return [int(x) for x in h.coeffs()]


def check_raising(P0, m0, n, stats, enumerate_rank=0, verbose=False):
    """(a) and (b) for one base pair and one n; returns a dict"""
    cm0 = mass_general(P0, m0)
    if cm0 is None or cm0 < Fr(1, 2) - Fr(1, 2 * n):
        return None
    S0 = S0_of(P0, m0)
    r0 = S0.degree()
    K = 6 * (r0 + n) + 80
    f0 = series_of_pair(P0, m0, K + 4)
    f = [1] + [f0[j] - (1 if j % n else 0) for j in range(1, K + 4)]
    rec = pair_from_series(f, K)
    stats['cases'] += 1
    if rec is None:
        stats['(a) FAILED: no pair'] += 1
        return None
    m, P, consistent, pis = rec
    ok_a = (m == 1 and abs(P[0]) == 1 and consistent and pis)
    eps, S1, S2 = polys(P)
    same = (divmod(fmpz_poly(S1), salem_factor(S_of(P0, m0)))[1] == 0)
    stats['(a) pair (P, 1) with |P(0)| = 1, P a Pisot polynomial, same number (exact)'] += bool(ok_a and same)
    f1 = R.coeffs_f1(P, K)
    stats['(a) coefficients f_j(P,1) = f0_j - [n does not divide j]'] += (f1[1:K] == f[1:K])
    kind, cm = mass(P)
    stats['(a) mass of (P,1) = c_0 - 1/2 + 1/(2n)'] += (R.mass1(P) == cm0 - Fr(1, 2) + Fr(1, 2 * n))
    out = dict(P=P, mass2=cm, res=resultant_with_omega(S0, n))
    # (b)
    h = crt_root(S0, n)
    stats['Res(S0, 1 + z + ... + z^(n-1)) = +-1'] += (abs(out['res']) == 1)
    stats['h exists'] += (h is not None)
    if (h is not None) != (abs(out['res']) == 1):
        stats['h exists although the resultant is not +-1 (or conversely)'] += 1
    out['h'] = h
    if h is not None:
        r = len(S1) - 1 if eps == -1 else len(S1)
        N = K + 2 * r + 10
        s = sdiv(S2, R.pmul([1, -1], S1), N)
        psi = [2] + [int(v) for v in s[1:]]
        hv = {i: x for i, x in enumerate(h) if x}
        phi0 = [2] + [-(f0[j + 1] - 2 * f0[j] + (f0[j - 1] if j > 1 else 1)) for j in range(1, K)]
        phi = [sum(a * b * psi[abs(j + jb - ja)] for ja, a in hv.items() for jb, b in hv.items()) for j in range(K)]
        stats['(b) <rho, V^j rho> = phi_0(j), 0 <= j < K'] += (phi == phi0)
        b = divide_by_z_minus_one(hv)
        Nb = sum(x * y * psi[abs(i - j)] for i, x in b.items() for j, y in b.items())
        b1 = sum(b.values())
        nrm = Fr(Nb) - Fr(b1 * b1) / (1 - 2 * cm)
        stats['(b) (i) N(h) = 2'] += (phi[0] == 2)
        stats['(b) (iii): N(b) - b(1)^2/(1-2c) = 1 - 2 c_0'] += (nrm == 1 - 2 * cm0)
        tau = Dc(repr(float(R.largest_real_root(S1))))
        ht = sum(Dc(v) * tau ** i for i, v in hv.items()) * sum(Dc(v) * tau ** (-i) for i, v in hv.items())
        stats['(b) (ii): h(tau) h(1/tau) < 0'] += bool(ht < 0)
        ok, mm, Pp, info = H.pair_from_sequence(phi + [0], K - 1)
        stats['(b) the pair of rho is (P_0, m_0)'] += bool(ok and mm == m0 and Pp == list(P0))
        out['deg_h'] = len(h) - 1
    if enumerate_rank and (len(S1) - (1 if eps == -1 else 0)) <= enumerate_rank:
        L = H.build_V(P)
        rr = L['r']
        KK = 6 * rr + 60
        s = sdiv(S2, R.pmul([1, -1], S1), KK + 2 * rr + 10)
        psi = [2] + [int(v) for v in s[1:]]
        cross, inside = VL.crossing_roots(L, 0.0)
        found = collections.Counter()
        nperp = 0
        for t, x in cross:
            if sum(x) != 0:
                continue
            nperp += 1
            cv = {i: xi for i, xi in enumerate(x) if xi}
            phi = [sum(ci * cj * psi[abs(k + j - i)] for i, ci in cv.items() for j, cj in cv.items()) for k in range(KK + 1)]
            ok, mm, Pp, info = H.pair_from_sequence(phi, KK)
            if ok and mm >= 2:
                found[(mm, tuple(Pp))] += 1
        out.update(n_cross=len(cross), n_perp=nperp, n_good=sum(found.values()), base_found=((m0, tuple(P0)) in found), found=sorted(found),
                   ms=dict(sorted(collections.Counter(k[0] for k in found.elements()).items())))
        stats['enumerations'] += 1
        if h is not None:
            stats['enumeration: the pair (P_0, m_0) is among the pairs of the crossed roots (when h exists)'] += out['base_found']
            stats['enumerations with h'] += 1
    return out


def part_A():
    print('=== Part A: raising of known pairs of level one, n = 2..6', flush=True)
    stats = collections.Counter()
    bases = [([-1, -1, 0, 1], 8), ([-1, -1, -1, -1, -1, -1, 0, 1], 4), ([-1, -2, -2, -2, -2, -2, -1, 0, 1], 3)]
    pairs = [c for c, th in load_pairs()]
    # every eighth pair of the list of 576, exponent 2
    bases += [(c, 2) for c in pairs[::8]]
    t0 = time.time()
    used = 0
    for P0, m0 in bases:
        for n in range(2, 7):
            out = check_raising(P0, m0, n, stats, enumerate_rank=24)
            used += (out is not None)
    print('   base pairs: %d, cases (base pair, n) with c_0 >= 1/2 - 1/(2n): %d   (%.0f s)' % (len(bases), stats['cases'], time.time() - t0))
    for k, v in stats.items():
        print('   %-88s %d' % (k, v))
    c = stats['cases']
    expect('(a) holds in all cases', (stats['(a) pair (P, 1) with |P(0)| = 1, P a Pisot polynomial, same number (exact)'],
                                      stats['(a) coefficients f_j(P,1) = f0_j - [n does not divide j]'],
                                      stats['(a) mass of (P,1) = c_0 - 1/2 + 1/(2n)']), (c, c, c))
    hx = stats['h exists']
    expect('h exists exactly when the resultant is +-1', (stats['Res(S0, 1 + z + ... + z^(n-1)) = +-1'], stats['h exists although the resultant is not +-1 (or conversely)']), (hx, 0))
    expect('(b) holds whenever h exists', (stats['(b) <rho, V^j rho> = phi_0(j), 0 <= j < K'], stats['(b) (i) N(h) = 2'],
                                           stats['(b) (iii): N(b) - b(1)^2/(1-2c) = 1 - 2 c_0'], stats['(b) (ii): h(tau) h(1/tau) < 0'],
                                           stats['(b) the pair of rho is (P_0, m_0)']), (hx, hx, hx, hx, hx))
    expect('enumeration finds the pair (P_0, m_0) whenever h exists',
           stats['enumeration: the pair (P_0, m_0) is among the pairs of the crossed roots (when h exists)'], stats['enumerations with h'])


def part_B(kmax):
    print('=== Part B: the family z P_k = z^n L + (z^n - 1) C, n = k - 9, 11 <= k <= %d' % kmax, flush=True)
    Lp = fmpz_poly(LEHMER)
    z = fmpz_poly([0, 1])
    Cp = z * fmpz_poly([1, 1]) * fmpz_poly([1, 1, 1]) * fmpz_poly([1, 0, 0, 0, 0, -1])
    A = Lp + Cp
    B = fmpz_poly([int(x) for x in (-Cp).coeffs()][1:])
    print('   C =', [int(x) for x in Cp.coeffs()], ' A = L + C =', [int(x) for x in A.coeffs()], ' B = -C/z =', [int(x) for x in B.coeffs()])
    expect('C is anti-reciprocal of degree 10', [int(x) for x in Cp.coeffs()] + [0], [-int(x) for x in ([int(y) for y in Cp.coeffs()] + [0])[::-1]])
    P0 = [-1, -1, 0, 1]; m0 = 8
    expect('z^8 (z^3 - z - 1) = z L + (z - 1) C', z ** 8 * fmpz_poly(P0) == z * Lp + fmpz_poly([-1, 1]) * Cp, True)
    expect('S_8 of (z^3 - z - 1, 8) = (z - 1) L', fmpz_poly(S_of(P0, m0)) == fmpz_poly([-1, 1]) * Lp, True)
    # the coefficients f0_j of F_0: zero for j <= 7, <= -1 for j >= 8
    f0 = series_of_pair(P0, m0, 4000)
    tau = R.largest_real_root(LEHMER)
    a = 1 / tau
    Sd = np.polyder(np.poly1d(S_of(P0, m0)[::-1]))
    rho2 = -a ** 8 * np.polyval(P0[::-1], a) / Sd(a)                 # 2 rho = residue of F_0 at a
    J0 = next(j for j in range(1, 4000) if rho2 * tau * (tau ** (j / 2) - tau ** (-j / 2)) ** 2 > 1.05)
    print('   2 rho = %.6f; the bound f0_j <= 1 - 2 rho tau (tau^(j/2) - tau^(-j/2))^2 is negative from j = %d on' % (rho2, J0))
    expect('f0_j = 0 for 1 <= j <= 7 and f0_j <= -1 for 8 <= j <= 4000', (all(f0[j] == 0 for j in range(1, 8)), all(f0[j] <= -1 for j in range(8, 4001))), (True, True))
    expect('the bound applies from an index below 4000', J0 < 4000, True)
    stats = collections.Counter()
    rows = []
    for k in range(11, kmax + 1):
        n = k - 9
        zP = z ** n * Lp + (z ** n - 1) * Cp
        Pk = [int(x) for x in zP.coeffs()][1:]
        assert [int(x) for x in zP.coeffs()][0] == 0 and len(Pk) == k + 1
        stats['k'] += 1
        stats['P_k = z^(k-10) A + B'] += (fmpz_poly(Pk) == z ** (k - 10) * A + B)
        eps, S1, S2 = polys(Pk)
        stats['z P_k - P_k^* = (z^n - 1) L'] += (fmpz_poly(S1) == (z ** n - 1) * Lp)
        stats['P_k is a Pisot polynomial (numerical test of the roots)'] += (pisot_root(Pk) is not None)
        stats['gcd(P_k, P_k^*) = 1'] += (fmpz_poly(Pk).gcd(fmpz_poly(Pk[::-1])).degree() == 0)
        kind, cm = mass(Pk)
        stats['mass of (P_k, 2) = 1/(2(k-8))'] += (cm == Fr(1, 2 * (k - 8)))
        f1 = R.coeffs_f1(Pk, 3000)
        zero = [j for j in range(2, 3001) if f1[j] == 0]
        stats['vanishing coefficients f_j(P_k,1), j <= 3000: exactly the multiples of n which are <= 7'] += (zero == [j for j in range(2, 8) if j % n == 0])
        out = check_raising(P0, m0, n, stats, enumerate_rank=(ENUM_RANK if k < ENUM_RANK else 0))
        stats['the polynomial of (a) is P_k'] += (out['P'] == Pk)
        rows.append((k, n, out))
        print('   k = %2d  n = %2d  |Res(L, z^n - 1)| = %-6d h exists: %-5s vanishing f_j: %-10s %s'
              % (k, n, abs(out['res']), out['h'] is not None, zero[:3] or 'none',
                 ('crossed roots %d, orthogonal to f %d, with (iii) %d, exponents %s' % (out['n_cross'], out['n_perp'], out['n_good'], out['ms'])) if 'n_cross' in out else ''), flush=True)
    for key, v in stats.items():
        print('   %-88s %d' % (key, v))
    nk = stats['k']
    for key in ('P_k = z^(k-10) A + B', 'z P_k - P_k^* = (z^n - 1) L', 'P_k is a Pisot polynomial (numerical test of the roots)', 'gcd(P_k, P_k^*) = 1',
                'mass of (P_k, 2) = 1/(2(k-8))', 'vanishing coefficients f_j(P_k,1), j <= 3000: exactly the multiples of n which are <= 7',
                'the polynomial of (a) is P_k', '(a) pair (P, 1) with |P(0)| = 1, P a Pisot polynomial, same number (exact)'):
        expect(key[:66], stats[key], nk)
    hx = stats['h exists']
    expect('(b) holds whenever h exists', (stats['(b) <rho, V^j rho> = phi_0(j), 0 <= j < K'], stats['(b) (iii): N(b) - b(1)^2/(1-2c) = 1 - 2 c_0'],
                                           stats['(b) (ii): h(tau) h(1/tau) < 0'], stats['(b) the pair of rho is (P_0, m_0)']), (hx, hx, hx, hx))
    enum = [(k, n, out) for k, n, out in rows if 'n_cross' in out]
    if enum:
        ten = [(k, out) for k, n, out in enum if out['n_cross'] == 10]
        one = [(k, out) for k, n, out in enum if out['n_cross'] == 1]
        zero = [k for k, n, out in enum if out['n_cross'] == 0]
        print('   enumeration for 11 <= k <= %d:' % enum[-1][0])
        print('      10 crossed roots: k =', [k for k, out in ten])
        print('       1 crossed root : k =', [k for k, out in one])
        print('       no crossed root: k =', zero)
        expect('every k has 10, 1 or 0 crossed roots', len(ten) + len(one) + len(zero), len(enum))
        expect('10 roots exactly when |Res(L, z^n - 1)| = 1, 1 root exactly when it is 9',
               ([k for k, out in ten], [k for k, out in one]),
               ([k for k, n, out in enum if abs(out['res']) == 1], [k for k, n, out in enum if abs(out['res']) == 9]))
        expect('all the crossed roots are orthogonal to f and satisfy (iii)', all(out['n_cross'] == out['n_perp'] == out['n_good'] for k, n, out in enum), True)
        expect('the ten pairs are the same for every k with 10 roots', all(out['found'] == ten[0][1]['found'] and len(out['found']) == 10 for k, out in ten), True)
        expect('the pair is the same for every k with 1 root, and it is one of the ten', (all(out['found'] == one[0][1]['found'] for k, out in one), one[0][1]['found'][0] in ten[0][1]['found']), (True, True))
        print('      the ten pairs (m\', P\' ascending):')
        for mm, Pp in ten[0][1]['found']:
            print('         m\' = %d  P\' = %s  S_m\' = (z - 1) L: %s' % (mm, list(Pp), fmpz_poly(S_of(list(Pp), mm)) == fmpz_poly([-1, 1]) * Lp))
        print('      the pair for the k with one root:', one[0][1]['found'])
        if enum[-1][0] == 47:
            expect('k with 10 roots (11 <= k <= 47)', [k for k, out in ten], [11, 12, 14, 15, 16, 18, 19, 20, 22, 26, 27, 30, 32, 36, 38, 43, 46])
            expect('k with 1 root (11 <= k <= 47)', [k for k, out in one], [13, 17, 25, 29])
            expect('number of k without crossed root (11 <= k <= 47)', len(zero), 16)
    units = [n for n in range(1, 201) if abs(resultant_with_cyclic(Lp, n)) == 1]
    expect('n <= 200 with |Res(L, z^n - 1)| = 1', units, [1, 2, 3, 5, 6, 7, 9, 10, 11, 13, 17, 18, 21, 23, 27, 29, 34, 37, 47, 63, 65, 74])
    print('   n <= 200 with |Res(L, z^n - 1)| = 1:', units)
    print('   |Res(L, z^n - 1)| for n = 1..24:', [abs(resultant_with_cyclic(Lp, n)) for n in range(1, 25)])
    # the explicit h for n = 10 (k = 19)
    h = crt_root(Lp, 10)
    print('   n = 10: h =', h)
    return units


def main():
    global ENUM_RANK
    kmax = int(sys.argv[1]) if len(sys.argv) > 1 else 56
    if len(sys.argv) > 2:
        ENUM_RANK = int(sys.argv[2])
    t0 = time.time()
    part_A()
    part_B(kmax)
    print('time: %.0f s' % (time.time() - t0))
    print('ALL CHECKS PASSED' if not FAIL else 'FAILED: %s' % FAIL)
    sys.exit(0 if not FAIL else 1)


if __name__ == '__main__':
    main()
