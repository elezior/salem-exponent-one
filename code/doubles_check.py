"""Section 13 (version 5): the pairs (P, 1) with |P(0)| = 1 whose coefficients are all odd ("doubles").

For the six known Salem numbers of degree at most 10, the pairs (P, 1) with |P(0)| = 1 and S_1 = M or (z - 1) M
(M the Salem polynomial) are found as measures of total mass 2, as in level2_probe.py.  For each of them:

 (a) all the coefficients f_n, 1 <= n < 400, are odd  <=>  P = P* modulo 2            (Proposition 38(a));
 (b) when they are odd: the numbers (f_n + 1)/2 are the coefficients of a function F' = 1/2 + ...; the pair
     (P', m') with F' = F_(P', m') is rebuilt from this series alone, and then tested directly:
     m' >= 2; P' is monic with integer coefficients and exactly one root outside the unit circle; the Salem
     polynomial divides z^m' P' + eps' P'^*; the power series 1/2 - x^m' P'/(x^m' P' + eps' P'^*) has the
     coefficients (f_n + 1)/2; and the mass of (P', m') at the point 1 (formula of Section 2) is the mass of
     (P, 1) divided by 2, plus 1/4                                                   (Proposition 38(b), (c));
 (c) the counts, and for Lehmer's number: none of the coefficients of the 121 pairs without vanishing
     coefficient for n < 400 vanishes for any n, by the bound |f_n| >= K (cosh nl - 1) - 1 with a lower bound
     K <= 4 rho tau read on the sequence (Remark 37(4)).

Usage:  python doubles_check.py
"""
import json
import math
import os
import sys
from fractions import Fraction as Fr

from flint import fmpq, fmpq_mat, fmpz_poly

from moment_measures import Search, trace_poly, beta_for, numerator
from level2_probe import r_sequence, rebuild_P, pisot, KMAX, W

HERE = os.path.dirname(os.path.abspath(__file__))
FAILS = []


def expect(label, got, want):
    ok = (got == want)
    print('   EXPECT %-84s %s  (computed %s)' % (label, 'ok' if ok else 'FAILED, expected %s' % (want,), got))
    if not ok:
        FAILS.append(label)


def series_u(rp, n):
    """u = (1/2 - F')/(1/2 + F') for F' = 1/2 + sum rp_k x^k, up to x^n (integers)"""
    den = [1] + [int(x) for x in rp[1:n + 1]]
    num = [0] + [-int(x) for x in rp[1:n + 1]]
    u = []
    for k in range(n + 1):
        u.append(num[k] - sum(den[j] * u[k - j] for j in range(1, k + 1)))
    return u


def rebuild_from_u(u, d):
    """u = eps x A(x)/B(x) with B = A*, B(0) = 1, deg <= d: returns (A ascending, eps) or None"""
    n = len(u) - 1
    while d >= 1:
        if 2 * d + 1 > n:
            d -= 1
            continue
        M = fmpq_mat(d, d, [fmpq(u[k - i]) for k in range(d + 2, 2 * d + 2) for i in range(1, d + 1)])
        b = fmpq_mat(d, 1, [fmpq(-u[k]) for k in range(d + 2, 2 * d + 2)])
        try:
            X = M.solve(b)
        except ZeroDivisionError:
            d -= 1
            continue
        B = [Fr(1)] + [Fr(int(X[i, 0].p), int(X[i, 0].q)) for i in range(d)]
        if any(x.denominator != 1 for x in B):
            return None
        B = [int(x) for x in B]
        A = [sum(B[j] * u[i + 1 - j] for j in range(0, min(i + 1, d) + 1)) for i in range(d + 1)]
        for k in range(d + 2, n + 1):
            if sum(B[i] * u[k - i] for i in range(d + 1)) != 0:
                return None
        for eps in (1, -1):
            if [eps * a for a in A] == B[::-1]:
                return [eps * a for a in A], eps
        return None
    return None


def mass_at_one(P, m, eps):
    """mass at 1 of a pair which produces a number: 0 if eps = +1, 1/(2 (m - m_c)) if eps = -1,
    m_c = k - 2 P'(1)/P(1)   (Section 2)"""
    if eps == 1:
        return Fr(0)
    k = len(P) - 1
    p1 = sum(P)
    d1 = sum(i * c for i, c in enumerate(P))
    mc = k - Fr(2 * d1, p1)
    return 1 / (2 * (m - mc))


def series_F(P, m, eps, n):
    """coefficients r_1..r_n of F_(P,m) = 1/2 - x^m P/(x^m P + eps P*) (integers)"""
    k = len(P) - 1
    S = [0] * (m + k + 1)
    for i, c in enumerate(P):
        S[i + m] += c
        S[k - i] += eps * c
    num = [0] * m + list(P)
    g = []
    for j in range(n + 1):
        v = (num[j] if j < len(num) else 0) - sum(S[i] * g[j - i] for i in range(1, min(j, len(S) - 1) + 1))
        q, rem = divmod(v, S[0])
        assert rem == 0
        g.append(q)
    return [-x for x in g]


def main():
    known = json.load(open(os.path.join(HERE, 'out', 'known47.json')))
    bad_a = bad_b = 0
    npairs = 0
    table = []
    lehmer = dict(pure=0, odd=0, vanishing=0, maxn0=0)
    for kn in known:
        if kn['deg'] > 10:
            continue
        M = kn['M']
        Mz = fmpz_poly([int(c) for c in M])
        Rp = trace_poly(M)
        tau, beta = beta_for(M)
        l = math.log(tau)
        S = Search(Rp, [], beta)
        S.run([W])
        n_pair = n_odd = n_pure = 0
        ex = None
        for p, s in S.found.values():
            if int(p(2)) == 0:
                continue
            h = numerator(p, s)
            q = Fr(int(h(2)), int(p(2)))
            if q > Fr(1, 2):
                continue
            r, c = r_sequence(p, s, KMAX)
            deg_S = 2 * p.degree() - (1 if int(p(-2)) == 0 else 0) + (1 if q < Fr(1, 2) else 0)
            rb = rebuild_P(r, deg_S - 1)
            if rb is None:
                bad_a += 1
                continue
            P, eps = rb
            n_pair += 1
            npairs += 1
            k = len(P) - 1
            odd = all(x % 2 == 1 for x in r[1:KMAX])
            congruent = all((P[i] - P[k - i]) % 2 == 0 for i in range(k + 1))
            if odd != congruent:
                bad_a += 1
            pure = all(x <= -1 for x in r[1:KMAX])
            n_pure += pure
            if kn['value'].startswith('1.17628') and pure:
                lehmer['pure'] += 1
                lehmer['odd'] += odd
                # K <= 4 rho tau:  |r_n| <= K cosh(nl) + 1 + K
                K = (abs(r[300]) - 1) / (math.cosh(300 * l) + 1) * (1 - 1e-9)
                n0 = 1
                while K * (math.cosh(n0 * l) - 1) - 1 <= 1:
                    n0 += 1
                lehmer['maxn0'] = max(lehmer['maxn0'], n0)
                if any(x == 0 for x in r[1:n0 + 1]):
                    lehmer['vanishing'] += 1
            if not odd:
                continue
            n_odd += 1
            # (b) the pair (P', m') of F' = (F + P_1/2)/2
            rp = [1] + [(x + 1) // 2 for x in r[1:KMAX]]
            ok = all((x + 1) % 2 == 0 for x in r[1:KMAX]) and rp[1] == 0
            u = series_u(rp, 2 * deg_S + 12)
            mp = next(j for j in range(1, len(u)) if u[j] != 0)
            ok = ok and mp >= 2
            res = rebuild_from_u(u[mp - 1:], deg_S + 2 - mp)
            if res is None:
                bad_b += 1
                continue
            Pp, epsp = res
            kp = len(Pp) - 1
            th, nout, non = pisot(Pp)
            ok = ok and th is not None and Pp[-1] == 1
            Sp = [0] * (mp + kp + 1)
            for i, cc in enumerate(Pp):
                Sp[i + mp] += cc
                Sp[kp - i] += epsp * cc
            quo, rem = divmod(fmpz_poly(Sp), Mz)
            ok = ok and rem == 0
            ok = ok and series_F(Pp, mp, epsp, 120) [1:] == rp[1:121]
            ok = ok and mass_at_one(Pp, mp, epsp) == mass_at_one(P, 1, eps) / 2 + Fr(1, 4)
            ok = ok and mass_at_one(Pp, mp, epsp) >= Fr(1, 4)
            if not ok:
                bad_b += 1
            if ex is None:
                ex = (P, eps, Pp, mp, epsp, str(mass_at_one(Pp, mp, epsp)))
        table.append((kn['value'][:7], n_pair, n_pure, n_odd))
        print('  %s (degree %d): pairs (P, 1) with |P(0)| = 1: %d, without vanishing coefficient: %d, with only odd coefficients: %d'
              % (kn['value'][:10], kn['deg'], n_pair, n_pure, n_odd), flush=True)
        if ex:
            print('        example: P = %s (eps = %+d) is the double of (P\', m\') = (%s, %d), eps\' = %+d, mass at 1: %s'
                  % (ex[0], ex[1], ex[2], ex[3], ex[4], ex[5]))
    expect('pairs (P, 1) examined', npairs, 775)
    expect('(a) all coefficients odd <=> P = P* mod 2: failures', bad_a, 0)
    expect('(b) the double is a pair (P\', m\') with m\' >= 2, the same number, mass at 1 >= 1/4: failures', bad_b, 0)
    expect('(number, pairs, without vanishing coefficient, with only odd coefficients)', table, TABLE)
    expect('Lehmer: (pairs without vanishing coefficient for n < 400, of which with only odd coefficients)',
           (lehmer['pure'], lehmer['odd']), (121, 10))
    expect('Lehmer: of these, pairs with a vanishing coefficient at some n (by the bound)', lehmer['vanishing'], 0)
    expect('Lehmer: largest n needed in the bound', lehmer['maxn0'], 10)
    print('ALL CHECKS PASSED' if not FAILS else 'FAILED: %s' % FAILS)
    sys.exit(0 if not FAILS else 1)


TABLE = [('1.17628', 127, 121, 10), ('1.21639', 131, 127, 11), ('1.23039', 100, 99, 6),
         ('1.26123', 183, 180, 12), ('1.28063', 57, 55, 7), ('1.29348', 177, 174, 13)]


if __name__ == '__main__':
    main()
