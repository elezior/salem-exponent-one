"""Exploration (22 December 2026, evening): the measures of TOTAL MASS 2 with integral moments carried by the roots
of R * prod Psi_j, for the known small Salem numbers, i.e. the pairs (P, 1) with |P(0)| = 1 ("level 2").

Dictionary used (see ADDENDUM_2026-12-22_evening.md, point 4): a pair (P, 1) with |P(0)| = w - 1 is a positive measure mu of total mass w
on the roots of Q = R * prod Psi_j (no atom at 2) with integral moments, a mass at y_tau and
q = sum mu_i / (2 - y_i) <= 1/2.  With c_k = sum mu_i D_k(y_i) (D_k(x + 1/x) = x^k + x^-k) the coefficients r_k of
F = 1/2 + sum r_k x^k are given by r_0 = 1, r_1 = 1 - w, r_(k+1) = 2 r_k - r_(k-1) - c_k.
r_n = 0 for some n >= 2: the root g^n f - f of norm 2 is crossed by the axis (the pair is a pair of exponent >= 2
in disguise).  r_n <= -1 for all n >= 1: "necklace" (no such root).

For each measure the polynomial P is rebuilt from the series u = (1/2 - F)/(1/2 + F) = eps x P(x)/P*(x) and tested:
reciprocity of the two polynomials found, one root outside the unit circle.

Usage:  python level2_probe.py [supplement j,j,...] [maximal degree of the Salem number]
"""
import json
import os
import sys
import time
from fractions import Fraction as Fr

import numpy as np
from flint import fmpq, fmpq_mat, fmpz_poly

from moment_measures import Search, trace_poly, psi, beta_for, numerator, extend, dickson

HERE = os.path.dirname(os.path.abspath(__file__))
W = 2
KMAX = 400


def r_sequence(p, s, K):
    d = p.degree()
    sx = extend(s, p, K + 2)
    D = dickson(K + 1)
    c = [sum(co * sx[i] for i, co in enumerate(D[k])) for k in range(K + 1)]
    assert c[0] == 2 * W
    r = [1, 1 - W]
    for k in range(1, K):
        r.append(2 * r[k] - r[k - 1] - c[k])
    return r, c


def rebuild_P(r, d):
    """P (ascending list), eps, from u = (1/2 - F)/(1/2 + F) = eps x P(x)/P*(x), for a P of degree d; None if it fails"""
    n = 2 * d + 6
    den = [1] + [int(x) for x in r[1:n + 1]]          # 1/2 + F = 1 + sum_{k>=1} r_k x^k
    num = [0] + [-int(x) for x in r[1:n + 1]]         # 1/2 - F
    u = []
    for k in range(n + 1):
        u.append(num[k] - sum(den[j] * u[k - j] for j in range(1, k + 1)))
    while d >= 1:
        # B = P*, B_0 = 1: sum_i B_i u_(k-i) = 0 for k = d+2 .. 2d+1
        A = fmpq_mat(d, d, [fmpq(u[k - i]) for k in range(d + 2, 2 * d + 2) for i in range(1, d + 1)])
        b = fmpq_mat(d, 1, [fmpq(-u[k]) for k in range(d + 2, 2 * d + 2)])
        try:
            X = A.solve(b)
        except ZeroDivisionError:
            d -= 1
            continue
        B = [Fr(1)] + [Fr(int(X[i, 0].p), int(X[i, 0].q)) for i in range(d)]
        if any(x.denominator != 1 for x in B):
            return None
        B = [int(x) for x in B]
        Acoef = [sum(B[j] * u[i + 1 - j] for j in range(0, min(i + 1, d) + 1)) for i in range(d + 1)]
        # further coefficients must vanish
        for k in range(d + 2, n + 1):
            if sum(B[i] * u[k - i] for i in range(d + 1)) != 0:
                return None
        for eps in (1, -1):
            if [eps * a for a in Acoef] == B[::-1]:
                return [eps * a for a in Acoef], eps
        return None
    return None


def pisot(P):
    z = np.roots(P[::-1])
    out = [x for x in z if abs(x) > 1 + 1e-7]
    on = [x for x in z if abs(abs(x) - 1) <= 1e-7]
    if len(out) != 1 or abs(out[0].imag) > 1e-9:
        return None, len(out), len(on)
    return float(out[0].real), 1, len(on)


def main():
    I = tuple(int(x) for x in sys.argv[1].split(',')) if len(sys.argv) > 1 and sys.argv[1] not in ('', '-') else ()
    maxdeg = int(sys.argv[2]) if len(sys.argv) > 2 else 14
    known = json.load(open(os.path.join(HERE, 'out', 'known47.json')))
    print('measures of total mass %d with integral moments; supplement indices %s; Salem numbers of degree <= %d' % (W, list(I), maxdeg))
    smallest_necklace = None
    table = []
    bad_total = 0
    for kn in known:
        if kn['deg'] > maxdeg:
            continue
        M = kn['M']
        Rp = trace_poly(M)
        tau, beta = beta_for(M)
        cyc = [(j, psi(j)) for j in I]
        t0 = time.time()
        S = Search(Rp, [q for j, q in cyc], beta)
        S.run([W])
        n_all = n_pair = n_neck = n_dis = n_double = n_bad = n_pos = 0
        necks = []
        for p, s in S.found.values():
            if int(p(2)) == 0:
                continue
            n_all += 1
            h = numerator(p, s)
            q = Fr(int(h(2)), int(p(2)))
            if q > Fr(1, 2):
                continue
            n_pair += 1
            r, c = r_sequence(p, s, KMAX)
            if any(x > 0 for x in r[1:]):
                n_pos += 1
            sx = extend(s, p, 2 * p.degree())
            if all(x % 2 == 0 for x in sx):
                n_double += 1
            zero = next((k for k in range(2, KMAX) if r[k] == 0), None)
            deg_S = 2 * p.degree() - (1 if int(p(-2)) == 0 else 0) + (1 if q < Fr(1, 2) else 0)
            rb = rebuild_P(r, deg_S - 1)
            if rb is None:
                n_bad += 1
                continue
            P, eps = rb
            th, nout, non = pisot(P)
            if th is None or abs(P[0]) != 1:
                n_bad += 1
                continue
            if zero is None and all(x <= -1 for x in r[1:]):
                n_neck += 1
                necks.append((th, eps, P, r[1:9], str(q)))
            else:
                n_dis += 1
        print('  degree %2d  %s  level1 %-5s  mass-2 measures %5d  pairs (q <= 1/2) %5d  = with a zero r_n (n >= 2) %d + WITHOUT (necklaces) %d   [twice a measure of mass 1: %d; rebuild failed %d; positive r_n %d]  nodes %d  %.0f s'
              % (kn['deg'], kn['value'][:10], kn['level1'], n_all, n_pair, n_dis, n_neck, n_double, n_bad, n_pos, sum(S.nodes.values()), time.time() - t0), flush=True)
        table.append((kn['value'][:7], n_all, n_pair, n_dis, n_neck))
        bad_total += n_bad + n_pos
        for th, eps, P, rr, q in sorted(necks)[:3]:
            print('        necklace: theta = %.6f  eps = %+d  q = %s  r_1.. = %s  P = %s' % (th, eps, q, rr, P))
        if n_neck and smallest_necklace is None:
            smallest_necklace = kn['value'][:10]
    print('smallest of these Salem numbers with a necklace pair:', smallest_necklace)
    fails = []
    def expect(label, got, want):
        ok = (got == want)
        print('   EXPECT %-84s %s  (computed %s)' % (label, 'ok' if ok else 'FAILED, expected %s' % (want,), got))
        if not ok:
            fails.append(label)
    expect('every measure with q <= 1/2 gives a Pisot polynomial P with |P(0)| = 1; no positive coefficient', bad_total, 0)
    if I == () and maxdeg == 10:
        expect('degree <= 10, no supplement: (number, measures of mass 2, pairs, with a zero f_n, without)', table,
               [('1.17628', 130, 127, 6, 121), ('1.21639', 136, 131, 4, 127), ('1.23039', 104, 100, 1, 99),
                ('1.26123', 199, 183, 3, 180), ('1.28063', 58, 57, 2, 55), ('1.29348', 202, 177, 3, 174)])
    print('ALL CHECKS PASSED' if not fails else 'FAILED: %s' % fails)
    sys.exit(0 if not fails else 1)


if __name__ == '__main__':
    main()
