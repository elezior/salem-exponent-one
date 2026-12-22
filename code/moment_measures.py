"""Probability measures with integral moments carried by the roots of a given polynomial (22 December 2026).

Dictionary (Theorem 2 of the note on the exponent one, in the variable y = x + 1/x).  A root rho of an even
Lorentzian lattice whose mirror is crossed by the axis of an isometry g with eigenvalue tau, and such that g fixes
no vector of the span of the g^k rho, is the same thing as a probability measure mu on the roots y_i of
Q = R * prod_{j in I} Psi_j  (R = trace polynomial of the minimal polynomial M of tau, Psi_j = trace polynomial of
the cyclotomic polynomial Phi_j, j >= 2) with
     all the moments  s_k = sum mu_i y_i^k  integral,   mu > 0 at y_tau = tau + 1/tau.
(<rho, g^k rho> = sum mu_i D_k(y_i), D_k(x + 1/x) = x^k + 1/x^k.)  The root comes from a pair (P', m'), m' >= 2,
exactly when   c' = 1/2 - sum mu_i/(2 - y_i) >= 0.   An atom at y = 2 (Psi_1 = X - 2) is a component fixed by g.

For a monic integer polynomial Q with simple real roots in [-2, 2] and one root y_tau > 2, this program lists ALL
the probability measures on the roots of Q with integral moments and positive mass at y_tau, by a search in the
tree of the moments s_1, s_2, ...: the moment s_n of a measure on [-2, beta] lies in an interval given by the
earlier moments (Hankel determinants); all the integers of the interval are tried, in exact arithmetic.

Usage:  python moment_measures.py lehmer            the ten measures of Lehmer's number without supplement
        python moment_measures.py all47             the 47 known Salem numbers below 1.3, without supplement,
                                                    against the pairs of the lists
        python moment_measures.py six [maxcost]     the six numbers which no exponent >= 2 produces, with
                                                    cyclotomic supplements
        python moment_measures.py one i j,j,...     one of the six numbers (index i) with the supplement Psi_j
        python moment_measures.py all47supp j,j,... [workers]
                                                    the 47 numbers with a supplement, against the pairs of the
                                                    lists whose polynomial has these cyclotomic factors
"""
import collections
import json
import math
import os
import sys
import time
from decimal import Decimal as Dc, getcontext
from fractions import Fraction as Fr

from flint import fmpq, fmpq_mat, fmpz_mat, fmpz_poly

import hidden_roots_axis as H
from exponent_one_checks import S_of, mass_general, expect, FAIL

HERE = os.path.dirname(os.path.abspath(__file__))
getcontext().prec = 60
ALPHA = Fr(-2)


def dickson(kmax):
    """D_0..D_kmax as ascending coefficient lists: D_k(x + 1/x) = x^k + x^-k"""
    D = [[2], [0, 1]]
    for k in range(2, kmax + 1):
        a = [0] + D[k - 1]
        b = D[k - 2] + [0] * (len(a) - len(D[k - 2]))
        D.append([x - y for x, y in zip(a, b)])
    return D[:kmax + 1]


def trace_poly(M):
    """R with M(z) = z^g R(z + 1/z), for a reciprocal M of even degree 2g (ascending integer list)"""
    n = len(M) - 1
    assert n % 2 == 0 and list(M) == list(M)[::-1]
    g = n // 2
    D = dickson(g)
    Rc = [0] * (g + 1)
    Rc[0] += M[g]
    for k in range(1, g + 1):
        for i, c in enumerate(D[k]):
            Rc[i] += M[g + k] * c
    return fmpz_poly(Rc)


def psi(j):
    if j == 1:
        return fmpz_poly([-2, 1])
    if j == 2:
        return fmpz_poly([2, 1])
    return trace_poly([int(x) for x in fmpz_poly.cyclotomic(j).coeffs()])


def solve(A, b):
    """solution x of A x = b as a list of Fractions (A: list of rows of Fractions), None if singular"""
    n = len(b)
    if n == 0:
        return []
    Am = fmpq_mat(n, n, [fmpq(x.numerator, x.denominator) for row in A for x in row])
    bm = fmpq_mat(n, 1, [fmpq(x.numerator, x.denominator) for x in b])
    try:
        X = Am.solve(bm)
    except ZeroDivisionError:
        return None
    return [Fr(int(X[i, 0].p), int(X[i, 0].q)) for i in range(n)]


def bounds(s, beta):
    """interval [lo, hi] for the next moment s_n (n = len(s)) of a measure on [ALPHA, beta], and the coefficients
    c of the polynomial y^m - sum c_j y^j which vanishes on the support if s_n = lo"""
    n = len(s)
    al = ALPHA
    if n % 2 == 0:
        m = n // 2
        Hm = [[Fr(s[i + j]) for j in range(m)] for i in range(m)]
        v = [Fr(s[m + i]) for i in range(m)]
        c = solve(Hm, v)
        if c is None:
            return None
        lo = sum(ci * vi for ci, vi in zip(c, v))
        top = (al + beta) * s[2 * m - 1] - al * beta * s[2 * m - 2]
        if m == 1:
            hi = top
        else:
            G = [[(al + beta) * s[i + j + 1] - al * beta * s[i + j] - s[i + j + 2] for j in range(m - 1)] for i in range(m - 1)]
            gv = [(al + beta) * s[i + m] - al * beta * s[i + m - 1] - s[i + m + 1] for i in range(m - 1)]
            d = solve(G, gv)
            if d is None:
                return None
            hi = top - sum(di * gi for di, gi in zip(d, gv))
        return lo, hi, c
    m = (n - 1) // 2
    if m == 0:
        return al * s[0], beta * s[0], []
    A = [[s[i + j + 1] - al * s[i + j] for j in range(m)] for i in range(m)]
    a = [s[i + m + 1] - al * s[i + m] for i in range(m)]
    c = solve(A, a)
    B = [[beta * s[i + j] - s[i + j + 1] for j in range(m)] for i in range(m)]
    b = [beta * s[i + m] - s[i + m + 1] for i in range(m)]
    d = solve(B, b)
    if c is None or d is None:
        return None
    lo = al * s[2 * m] + sum(ci * ai for ci, ai in zip(c, a))
    hi = beta * s[2 * m] - sum(di * bi for di, bi in zip(d, b))
    return lo, hi, c


def numerator(p, s):
    """h with h/p = sum mu_i/(X - y_i) for the measure on the roots of p (monic, degree d) with moments s_0..s_(d-1)"""
    pc = [int(x) for x in p.coeffs()]
    d = len(pc) - 1
    return fmpz_poly([sum(pc[l] * s[l - j - 1] for l in range(j + 1, d + 1)) for j in range(d)])


def extend(s, p, K):
    """moments s_0..s_K of the measure on the roots of p with first moments s"""
    pc = [int(x) for x in p.coeffs()]
    d = len(pc) - 1
    s = list(s[:d])
    assert len(s) == d
    while len(s) <= K:
        k = len(s) - d
        s.append(-sum(pc[j] * s[k + j] for j in range(d)))
    return s


def positive_definite(s, d):
    """Hankel matrix (s_(i+j)), 0 <= i, j < d, positive definite (leading minors, exact integers)"""
    for k in range(1, d + 1):
        if int(fmpz_mat(k, k, [int(s[i + j]) for i in range(k) for j in range(k)]).det()) <= 0:
            return False
    return True


class Search:
    def __init__(self, Rpoly, supp, beta):
        self.R = Rpoly
        self.Q = Rpoly
        for q in supp:
            self.Q = self.Q * q
        self.N = self.Q.degree()
        self.beta = beta
        self.nodes = collections.Counter()
        self.found = {}

    def record(self, p, s):
        """measure on the roots of p (monic integer divisor of Q, divisible by R) with first moments s"""
        d = p.degree()
        sx = extend(s, p, 2 * d)
        if list(sx[:len(s)]) != [int(x) for x in s[:len(sx)]][:len(s)] and len(s) > d:
            if [int(x) for x in s] != sx[:len(s)]:
                return
        if not positive_definite(sx, d):
            return
        key = (tuple(int(x) for x in p.coeffs()), tuple(sx[:d]))
        self.found[key] = (p, sx[:d])

    def leaf_boundary(self, s, c, odd):
        m = len(c)
        cz = []
        for x in c:
            if x.denominator != 1:
                return
            cz.append(int(x))
        p = fmpz_poly([-x for x in cz] + [1])
        if odd:
            p = p * fmpz_poly([2, 1])
        q, r = divmod(self.Q, p)
        if r != 0:
            return
        q, r = divmod(p, self.R)
        if r != 0:
            return
        self.record(p, s)

    def leaf_full(self, s):
        h = numerator(self.Q, s)
        g = h.gcd(self.Q)
        if g.degree() > 0 and g[g.degree()] < 0:
            g = -g
        Q1 = divmod(self.Q, g)[0] if g.degree() > 0 else self.Q
        if divmod(Q1, self.R)[1] != 0:
            return
        sx = extend(s, self.Q, 2 * self.N)
        if not positive_definite(sx, Q1.degree()):
            return
        self.record(Q1, sx)

    def run(self, s=None):
        if s is None:
            s = [1]
        n = len(s)
        self.nodes[n] += 1
        if n == self.N:
            self.leaf_full(s)
            return
        bd = bounds(s, self.beta)
        if bd is None:
            return
        lo, hi, c = bd
        a = math.ceil(lo); b = math.floor(hi)
        for v in range(a, b + 1):
            if v == lo:
                if n >= 2 or True:
                    self.leaf_boundary(s + [v], c, odd=(n % 2 == 1))
                continue
            if v == hi:
                continue
            self.run(s + [v])


def describe(Rpoly, p, s, tau, cyc_index):
    """dictionary describing the measure on the roots of p with first moments s"""
    d = p.degree()
    h = numerator(p, s)
    sup = []
    rest = divmod(p, Rpoly)[0]
    for j, q in cyc_index:
        qq, r = divmod(rest, q)
        if r == 0:
            sup.append(j)
    atom2 = (int(p(2)) == 0)
    out = dict(deg=d, supplement=sup, atom_at_2=atom2)
    y = float(tau + 1 / tau)
    pd = fmpz_poly([int(x) * i for i, x in enumerate(p.coeffs())][1:])
    out['A'] = float(sum(int(x) * y ** i for i, x in enumerate(h.coeffs())) / sum(int(x) * y ** i for i, x in enumerate(pd.coeffs())))
    if not atom2:
        cp = Fr(1, 2) - Fr(int(h(2)), int(p(2)))
        out['c'] = cp
        K = 6 * (2 * d) + 80
        sx = extend(s, p, K)
        D = dickson(K)
        phi = [sum(c * sx[i] for i, c in enumerate(D[k])) for k in range(K + 1)]
        assert phi[0] == 2
        ok, m, Pp, info = H.pair_from_sequence(phi, K)
        out['pair'] = (m, tuple(Pp)) if (ok and m >= 2) else None
        out['m'] = m
        out['Pp'] = Pp
    return out


def beta_for(M):
    import numpy as np
    r = max(z.real for z in np.roots(M[::-1]) if abs(z.imag) < 1e-9)
    tau = Dc(repr(float(r)))
    for _ in range(60):
        f = sum(Dc(c) * tau ** i for i, c in enumerate(M))
        fp = sum(Dc(c) * i * tau ** (i - 1) for i, c in enumerate(M) if i)
        tau = tau - f / fp
    y = tau + 1 / tau
    beta = Fr(int(y * 10 ** 9) + 2, 10 ** 9)
    return tau, beta


def measures(M, I=()):
    """all the measures for the Salem polynomial M (ascending list) with support in R and Psi_j, j in I"""
    Rp = trace_poly(M)
    tau, beta = beta_for(M)
    cyc = [(j, psi(j)) for j in I]
    S = Search(Rp, [q for j, q in cyc], beta)
    S.run()
    out = [describe(Rp, p, s, tau, cyc) for p, s in S.found.values()]
    return out, sum(S.nodes.values()), max(S.nodes.values())


def lists_of_pairs():
    """dict: Salem polynomial (tuple) -> list of (m, P) of the 576 + m >= 3 pairs with S0 = M (no cyclotomic factor)"""
    from lattice_view import load_pairs as lp
    from exponent_one_checks import salem_factor
    from exponent_one_raising import S0_of
    d = collections.defaultdict(list)
    allp = collections.defaultdict(list)
    for P, m, th in lp():
        S0 = S0_of(P, m)
        Mf = salem_factor(S_of(P, m))
        key = tuple(int(x) for x in Mf.coeffs())
        allp[key].append((m, tuple(P)))
        if S0 == Mf:
            d[key].append((m, tuple(P)))
    return d, allp


def cmd_lehmer():
    M = [1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1]
    out, nodes, width = measures(M)
    print('Lehmer\'s number, no supplement: %d measures (nodes of the tree: %d, largest level: %d)' % (len(out), nodes, width))
    for o in sorted(out, key=lambda o: (o['m'], o['Pp'])):
        print('   c\' = %-5s A = %.6f  m\' = %d  P\' = %s  pair: %s' % (o['c'], o['A'], o['m'], o['Pp'], o['pair'] is not None))
    expect('Lehmer: ten measures, all with c\' >= 0, all pairs', (len(out), all(o['c'] >= 0 and o['pair'] for o in out)), (10, True))
    d, allp = lists_of_pairs()
    expect('Lehmer: the ten pairs are the pairs of the lists with S0 = L', sorted(o['pair'] for o in out), sorted(d[tuple(M)]))


def cmd_all47():
    known = json.load(open(os.path.join(HERE, 'out', 'known47.json')))
    d, allp = lists_of_pairs()
    print('the 47 known Salem numbers below 1.3, measures carried by the roots of R alone (no supplement)')
    tot = collections.Counter()
    t0 = time.time()
    for k in known:
        M = k['M']
        out, nodes, width = measures(M)
        good = sorted(o['pair'] for o in out if o['pair'])
        bad = [o for o in out if not o['pair']]
        listed = sorted(d.get(tuple(M), []))
        same = (good == listed)
        tot['numbers'] += 1
        tot['measures'] += len(out)
        tot['measures with c\' >= 0 (pairs)'] += len(good)
        tot['measures with c\' < 0'] += len(bad)
        tot['numbers for which the pairs found = the pairs of the lists with S0 = M'] += same
        tot['numbers of level 1 (41)'] += k['level1']
        if not k['level1']:
            tot['measures for the six numbers outside'] += len(out)
        print('   degree %2d  %s  level 1: %-5s measures: %2d  pairs: %2d (lists: %2d, equal: %s)  c\' < 0: %s  nodes %d'
              % (k['deg'], k['value'][:12], k['level1'], len(out), len(good), len(listed), same,
                 [str(o['c']) for o in bad], nodes), flush=True)
    print('  ', dict(tot), ' (%.0f s)' % (time.time() - t0))
    expect('for the 47 numbers, the pairs found = the pairs of the lists with S0 = M', tot['numbers for which the pairs found = the pairs of the lists with S0 = M'], 47)
    expect('measures without supplement: total, with c\' >= 0 (pairs), with c\' < 0',
           (tot['measures'], tot['measures with c\' >= 0 (pairs)'], tot['measures with c\' < 0']), (217, 181, 36))
    expect('measures without supplement for the six numbers which no exponent >= 2 produces', tot['measures for the six numbers outside'], 2)
    return tot


def _supp_job(args):
    M, I = args
    out, nodes, width = measures(M, I)
    return [dict(pair=o.get('pair'), c=str(o.get('c')), atom_at_2=o['atom_at_2'], supplement=list(o['supplement'])) for o in out], nodes


def cmd_all47supp(I, workers):
    """the 47 numbers with the supplement I: the measures with c' >= 0 against the pairs of the lists whose
    polynomial is M times cyclotomic polynomials Phi_j, j in I (in parallel)"""
    import multiprocessing as mp
    from exponent_one_raising import S0_of
    known = json.load(open(os.path.join(HERE, 'out', 'known47.json')))
    d, allp = lists_of_pairs()
    cyc = {j: fmpz_poly.cyclotomic(j) for j in I if j >= 2}
    expected = {}
    for k in known:
        key = tuple(k['M'])
        Mp = fmpz_poly(k['M'])
        exp = []
        for (m, P) in allp.get(key, []):
            cof, rem = divmod(S0_of(list(P), m), Mp)
            assert rem == 0
            fac = cof.factor()[1]
            if all(e == 1 and any(p == c for c in cyc.values()) for p, e in fac):
                exp.append((m, tuple(P)))
        expected[key] = sorted(exp)
    print('the 47 known Salem numbers below 1.3, measures carried by the roots of R and of Psi_j, j in %s' % list(I), flush=True)
    t0 = time.time()
    with mp.Pool(workers) as pool:
        res = pool.map(_supp_job, [(k['M'], I) for k in known], chunksize=1)
    tot = collections.Counter()
    for k, (out, nodes) in zip(known, res):
        good = sorted(tuple([o['pair'][0], tuple(o['pair'][1])]) for o in out if o['pair'])
        bad = [o for o in out if not o['pair']]
        exp = expected[tuple(k['M'])]
        same = (good == exp)
        tot['numbers'] += 1
        tot['measures'] += len(out)
        tot['measures with c\' >= 0 (pairs)'] += len(good)
        tot['measures with c\' < 0 or an atom at 2'] += len(bad)
        tot['measures with an atom at 2'] += sum(1 for o in bad if o['atom_at_2'])
        tot['measures without atom at 2 and with c\' >= 0 which are not pairs'] += sum(1 for o in bad if not o['atom_at_2'] and Fr(o['c']) >= 0)
        tot['numbers for which the pairs found = the pairs of the lists'] += same
        if not k['level1']:
            tot['pairs found for the six numbers outside'] += len(good)
            tot['measures for the six numbers outside'] += len(out)
        print('   degree %2d  %s  level 1: %-5s measures: %3d  pairs: %3d (lists: %3d, equal: %s)  others: %s  nodes %d'
              % (k['deg'], k['value'][:12], k['level1'], len(out), len(good), len(exp), same,
                 collections.Counter((o['c'] if not o['atom_at_2'] else 'atom at 2') for o in bad).most_common(6), nodes), flush=True)
    print('  ', dict(tot), ' (%.0f s)' % (time.time() - t0))
    expect('with the supplement, the pairs found = the pairs of the lists, for the 47 numbers', tot['numbers for which the pairs found = the pairs of the lists'], 47)
    expect('no pair for the six numbers which no exponent >= 2 produces', tot['pairs found for the six numbers outside'], 0)
    expect('every measure without atom at 2 and with c\' >= 0 is a pair', tot['measures without atom at 2 and with c\' >= 0 which are not pairs'], 0)
    six = [len(out) for k, (out, nodes) in zip(known, res) if not k['level1']]
    totals = (tot['measures'], tot['measures with c\' >= 0 (pairs)'], tot['measures with c\' < 0 or an atom at 2'], tot['measures with an atom at 2'], six)
    quoted = {(2, 3, 4, 6): (307, 258, 49, 0, [1, 0, 0, 0, 1, 1]),
              (1, 2, 3, 4, 5, 6, 8, 10, 12): (517, 377, 140, 62, [1, 0, 0, 0, 1, 1])}
    if tuple(I) in quoted:
        expect('measures, pairs, others, others with an atom at 2, measures of the six numbers', totals, quoted[tuple(I)])
    else:
        print('   measures, pairs, others, others with an atom at 2, measures of the six numbers:', totals)
    return tot


def resultants(M, jmax):
    Mp = fmpz_poly(M)
    out = {}
    for j in range(1, jmax + 1):
        r = abs(int(Mp.resultant(fmpz_poly.cyclotomic(j))))
        if r != 1:
            out[j] = r
    return out


def cmd_six(maxcost):
    six = json.load(open(os.path.join(HERE, 'out', 'six_outside.json')))
    print('the six known Salem numbers below 1.3 which no exponent >= 2 produces')
    for k in six:
        M = k['M']
        res = resultants(M, 120)
        print('degree %d  %s' % (k['deg'], k['value'][:14]))
        print('   cyclotomic indices j <= 120 with |Res(M, Phi_j)| > 1:', res)
        runs = [()]
        glued = [j for j in res if psi(j).degree() <= maxcost]
        for j in glued:
            runs.append((j,))
        small = tuple(j for j in (1, 2, 3, 4, 6) )
        runs.append(small)
        if glued:
            runs.append(tuple(sorted(set(glued[:3]) | {1, 2})))
        for I in runs:
            t0 = time.time()
            out, nodes, width = measures(M, I)
            print('   supplement %-22s degree of Q %2d: measures %d  (nodes %d, largest level %d, %.0f s)'
                  % (list(I), k['deg'] // 2 + sum(psi(j).degree() for j in I), len(out), nodes, width, time.time() - t0), flush=True)
            for o in out:
                print('      FOUND: supplement used %s, atom at 2: %s, A = %.6f, c\' = %s, pair: %s' % (o['supplement'], o['atom_at_2'], o['A'], o.get('c'), o.get('pair')))


def cmd_one(which, I):
    """one of the six numbers (index 0..5), one supplement: every measure carried by the roots of R and of the
    Psi_j, j in I (so every sub-supplement of I is covered)"""
    six = json.load(open(os.path.join(HERE, 'out', 'six_outside.json')))
    k = six[which]
    M = k['M']
    t0 = time.time()
    out, nodes, width = measures(M, I)
    print('degree %d  %s  supplement %s  degree of Q %d: measures %d  (nodes %d, largest level %d, %.0f s)'
          % (k['deg'], k['value'][:14], list(I), k['deg'] // 2 + sum(psi(j).degree() for j in I), len(out), nodes, width, time.time() - t0), flush=True)
    for o in out:
        print('   FOUND: supplement used %s, atom at 2: %s, A = %.9f, c\' = %s, pair: %s, m\' = %s, P\' = %s'
              % (o['supplement'], o['atom_at_2'], o['A'], o.get('c'), o.get('pair'), o.get('m'), o.get('Pp')))
    json.dump(dict(deg=k['deg'], value=k['value'], supplement=list(I), nodes=nodes,
                   measures=[dict(supplement=o['supplement'], atom_at_2=o['atom_at_2'], A=o['A'], c=str(o.get('c')),
                                  pair=(o.get('pair') is not None), m=o.get('m'), Pp=o.get('Pp')) for o in out]),
              open(os.path.join(HERE, 'out', 'moment_measures_six_%d_%s.json' % (k['deg'], '_'.join(str(j) for j in I))), 'w'))


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'lehmer'
    t0 = time.time()
    if cmd == 'one':
        cmd_one(int(sys.argv[2]), tuple(int(x) for x in sys.argv[3].split(',')) if len(sys.argv) > 3 and sys.argv[3] else ())
    elif cmd == 'lehmer':
        cmd_lehmer()
    elif cmd == 'all47':
        cmd_all47()
    elif cmd == 'all47supp':
        I = tuple(int(x) for x in sys.argv[2].split(',')) if len(sys.argv) > 2 else (1, 2, 3, 4, 6)
        cmd_all47supp(I, int(sys.argv[3]) if len(sys.argv) > 3 else 8)
    elif cmd == 'six':
        cmd_six(int(sys.argv[2]) if len(sys.argv) > 2 else 2)
    print('time: %.0f s' % (time.time() - t0))
    print('ALL CHECKS PASSED' if not FAIL else 'FAILED: %s' % FAIL)
    sys.exit(0 if not FAIL else 1)


if __name__ == '__main__':
    main()
