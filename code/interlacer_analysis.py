"""The interlacer of a measure and its trace lattice (22 December 2026).

A measure mu of the note on the exponent one (integral moments, carried by the roots of p = R * prod Psi_j, positive
mass at y_tau) is the same thing as a monic integer polynomial h of degree deg p - 1 which strictly interlaces p:
h/p = sum mu_i/(Y - y_i).  This program reads the measures saved by save_measures.py and checks, for each of them:

 1. h = (trace polynomial of a Salem number sigma, or nothing) * distinct Psi_i;  sigma < tau;
 2. q = h(2)/p(2) = int d mu/(2 - y):  h has the Salem factor exactly when q > 0;  mu is a pair exactly when
    q <= 1/2 (and c' = 1/2 - q);
 3. the characteristic polynomial of s_rho g:  (z-1)^a (z+1)^b z^(N-1) h(z + 1/z)  equals  z^(m'-1) P' + eps' P'^*
    (times z - 1 if eps' = +1), a = 1 - [2 is an atom], b = 1 - [-2 is an atom];
 4. the trace lattice L = (Z[Y]/(p), int f g d mu): positive definite, integral, of determinant |Res(p, h)|; the
    number of its vectors of norm 1; L is isometric to Z^N exactly when there are 2N of them, and then multiplication
    by Y is an integer symmetric matrix (the class of McKee and Smyth);
 5. the first step of the continued fraction: p = (Y - s_1) h - b^2 h_1, b^2 = s_2 - s_1^2.

    python interlacer_analysis.py [file]        default out/measures47_1_2_3_4_5_6_8_10_12.json
"""
import collections
import json
import math
import os
import sys
from fractions import Fraction as Fr

import numpy as np
from flint import fmpq_poly, fmpz_mat, fmpz_poly

import moment_measures as MM
from exponent_one_checks import S_of

HERE = os.path.dirname(os.path.abspath(__file__))
FAIL = []
# the fourteen Salem numbers below 1.3 which are Mahler measures of integer symmetric matrices
# (McKee and Smyth, Integer symmetric matrices of small spectral radius and small Mahler measure, Table 2;
#  the two other values of that table, 1.25364 and 1.28929, are not Salem numbers)
MCKEE_SMYTH_14 = ['1.17628', '1.18837', '1.20003', '1.21639', '1.21972', '1.23039', '1.23632', '1.24073', '1.25622',
                  '1.26123', '1.26730', '1.28064', '1.29349', '1.29568']


def expect(name, got, want):
    ok = (got == want)
    print('   EXPECT %-72s %s  (computed %s)' % (name, 'ok' if ok else 'FAILED, expected %s' % (want,), got))
    if not ok:
        FAIL.append(name)


def untrace(R):
    """z^n R(z + 1/z) for a polynomial R of degree n (fmpz_poly)"""
    n = R.degree()
    z = fmpz_poly([0, 1])
    w = fmpz_poly([1, 0, 1])
    out = fmpz_poly([0])
    for k, c in enumerate(R.coeffs()):
        out = out + int(c) * (w ** k) * (z ** (n - k))
    return out


PSI = {}


def psi_index(f):
    """j such that f = Psi_j, or None"""
    if not PSI:
        for j in range(1, 700):
            q = MM.psi(j)
            PSI[tuple(int(x) for x in q.coeffs())] = j
    return PSI.get(tuple(int(x) for x in f.coeffs()))


def norm_one_vectors(G):
    """number of vectors x with x^t G x = 1, for a positive definite integer Gram matrix G (list of lists);
    LLL reduction (exact), then enumeration with a floating Cholesky factor, each vector verified exactly"""
    n = len(G)
    Gm = fmpz_mat(n, n, [int(x) for row in G for x in row])
    L, T = Gm.lll(rep='gram', transform=True)
    Lr = [[int(L[i, j]) for j in range(n)] for i in range(n)]
    A = np.array(Lr, dtype=float)
    R = np.linalg.cholesky(A).T          # A = R^t R, R upper triangular
    count = 0
    x = [0] * n
    bound = 1.0 + 1e-7

    def rec(i, rest):
        nonlocal count
        if i < 0:
            if any(x):
                val = sum(Lr[a][b] * x[a] * x[b] for a in range(n) for b in range(n))
                if val == 1:
                    count += 1
            return
        c = sum(R[i][j] * x[j] for j in range(i + 1, n)) / R[i][i]
        rad = math.sqrt(max(rest, 0.0)) / R[i][i]
        lo = math.ceil(-c - rad - 1e-9)
        hi = math.floor(-c + rad + 1e-9)
        for v in range(lo, hi + 1):
            x[i] = v
            t = R[i][i] * (v + c)
            r2 = rest - t * t
            if r2 >= -1e-7:
                rec(i - 1, r2)
        x[i] = 0

    rec(n - 1, bound)
    return count


def b_of(p):
    return 0 if int(p(-2)) == 0 else 1


def coxeter_polynomial(adj):
    """characteristic polynomial of a Coxeter element of the simply laced diagram with adjacency lists adj
    (vertices 0..n-1): with the Cartan matrix C = U + U^t, U unipotent upper triangular, it is det(z U + U^t)"""
    n = len(adj)
    cartan = [[2 if i == j else (-1 if j in adj[i] else 0) for j in range(n)] for i in range(n)]
    c = fmpz_mat(n, n, [1 if i == j else 0 for i in range(n) for j in range(n)])
    for i in range(n):
        # the reflection s_i in the basis of the simple roots: e_j -> e_j - C_ij e_i
        s = fmpz_mat(n, n, [(1 if a == b else 0) - (cartan[i][b] if a == i else 0) for a in range(n) for b in range(n)])
        c = c * s
    return c.charpoly()


def e10_check(lehmer_h):
    """the ten interlacers of the trace polynomial of Lehmer's number against the ten diagrams E10 minus a vertex"""
    # E10 = T(1,2,6): branch vertex 0; arm of length 1: 1; arm of length 2: 2, 3; arm of length 6: 4..9
    edges = [(0, 1), (0, 2), (2, 3), (0, 4), (4, 5), (5, 6), (6, 7), (7, 8), (8, 9)]
    full = {i: set() for i in range(10)}
    for a, b in edges:
        full[a].add(b); full[b].add(a)
    lehmer = fmpz_poly([1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1])
    order = list(range(10))
    cox = coxeter_polynomial([sorted(full[i]) for i in order])
    ok_full = (cox == lehmer)
    sub = []
    for v in range(10):
        keep = [i for i in range(10) if i != v]
        idx = {i: k for k, i in enumerate(keep)}
        adj = [sorted(idx[j] for j in full[i] if j != v) for i in keep]
        sub.append(coxeter_polynomial(adj))
    ours = [(fmpz_poly([1, 1]) ** b) * untrace(h) for b, h in lehmer_h]
    key = lambda f: tuple(int(x) for x in f.coeffs())
    return ok_full, sorted(key(f) for f in sub) == sorted(key(f) for f in ours), len(ours)


def gram_of(p, s):
    """Gram matrix of the trace lattice in the basis 1, D_1, ..., D_(N-1) (D_k(x + 1/x) = x^k + x^-k)"""
    N = p.degree()
    sx = MM.extend(s, p, 2 * N)
    D = MM.dickson(2 * N)
    phi = [sum(c * sx[i] for i, c in enumerate(D[k])) for k in range(2 * N + 1)]
    G = [[0] * N for _ in range(N)]
    for i in range(N):
        for j in range(N):
            if i == 0 and j == 0:
                G[i][j] = 1
            elif i == 0 or j == 0:
                G[i][j] = phi[i + j]
            else:
                G[i][j] = phi[i + j] + phi[abs(i - j)]
    return G, sx


def main():
    name = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, 'out', 'measures47_1_2_3_4_5_6_8_10_12.json')
    rows = json.load(open(name))
    known = json.load(open(os.path.join(HERE, 'out', 'known47.json')))
    byM = {tuple(k['M']): k for k in known}
    J0 = sorted(int(x) for x in os.path.basename(name).replace('measures47_', '').replace('.json', '').split('_'))
    cyc = [(j, MM.psi(j)) for j in J0]
    tot = collections.Counter()
    zn_numbers = collections.defaultdict(list)
    per_number = collections.defaultdict(list)
    b2 = collections.Counter()
    sig_of = collections.defaultdict(set)
    cache = {}
    global lehmer_h
    lehmer_h = []
    for r in rows:
        M = r['M']
        key = tuple(M)
        if key not in cache:
            cache[key] = (MM.trace_poly(M), MM.beta_for(M)[0])
        Rp, tau = cache[key]
        p = fmpz_poly(r['p'])
        s = r['s']
        N = p.degree()
        h = MM.numerator(p, s)
        tot['measures'] += 1
        assert h.degree() == N - 1 and int(h[N - 1]) == 1
        # --- factorisation of p and of h
        J = []
        for f, e in p.factor()[1]:
            assert e == 1
            if f == Rp:
                continue
            j = psi_index(f)
            assert j is not None
            J.append(j)
        I = []
        sigma = None
        for f, e in h.factor()[1]:
            assert e == 1
            j = psi_index(f)
            if j is not None:
                I.append(j)
                continue
            assert sigma is None, 'two factors of h which are not cyclotomic'
            assert int(f(2)) < 0, 'a factor of h which is neither cyclotomic nor has a root > 2'
            Ms = tuple(int(x) for x in untrace(f).coeffs())
            sigma = (f, Ms)
        J.sort(); I.sort()
        atom2 = (1 in J)
        tot['measures with an atom at 2'] += atom2
        has_sigma = sigma is not None
        tot['h has a Salem factor'] += has_sigma
        if has_sigma:
            ks = byM.get(sigma[1])
            if ks is None:
                tot['sigma not among the 47 known numbers'] += 1
                sval = None
            else:
                sval = ks['value'][:12]
                tot['sigma among the 47'] += 1
                tot['sigma among the 41 numbers of the exponents >= 2'] += ks['level1']
                tot['sigma < tau'] += (float(ks['value']) < float(r['value']))
                sig_of[r['value'][:12]].add(sval)
        else:
            sval = None
        # --- q, the pair, the characteristic polynomial of s_rho g
        q = None
        pair = None
        if not atom2:
            q = Fr(int(h(2)), int(p(2)))
            tot['q > 0'] += (q > 0)
            tot['(q > 0) == (h has a Salem factor)'] += ((q > 0) == has_sigma)
            d = MM.describe(Rp, p, s, tau, cyc)
            pair = d['pair'] is not None
            tot['pairs'] += pair
            tot['(q <= 1/2) == pair'] += ((q <= Fr(1, 2)) == pair)
            tot['c\' == 1/2 - q'] += (d['c'] == Fr(1, 2) - q)
            kind = 'q <= 0' if q <= 0 else ('0 < q <= 1/2' if q <= Fr(1, 2) else 'q > 1/2')
            tot['measures without atom at 2 with ' + kind] += 1
            m1, Pp = d['m'], [int(x) for x in d['Pp']]
            tot['m\' = %d' % m1 if m1 <= 4 else 'm\' >= 5'] += 1
            tot['(q == 1/2) == (P\'(0) > 0)'] += ((q == Fr(1, 2)) == (Pp[0] > 0))
            if r['value'].startswith('1.17628') and not J:
                lehmer_h.append((b_of(p), h))
            if kind == 'q > 1/2':
                tot['q > 1/2 and m\' = 2'] += (m1 == 2)
            if m1 >= 2:
                a = 1
                b = 0 if int(p(-2)) == 0 else 1
                lhs = (fmpz_poly([-1, 1]) ** a) * (fmpz_poly([1, 1]) ** b) * untrace(h)
                rhs = fmpz_poly([int(x) for x in S_of(Pp, m1 - 1)])
                if Pp[0] > 0:
                    rhs = rhs * fmpz_poly([-1, 1])
                tot['det(z - s_rho g) = (z-1)(z+1)^b z^(N-1) h(z+1/z) checked'] += (lhs == rhs or lhs == -rhs)
            else:
                tot['m\' = 1 (identity not checked)'] += 1
        # --- the trace lattice
        G, sx = gram_of(p, s)
        det = int(fmpz_mat(N, N, [int(x) for row in G for x in row]).det())
        res = abs(int(p.resultant(h)))
        tot['det of the trace lattice == |Res(p, h)|'] += (det == res)
        tot['trace lattices of determinant 1'] += (det == 1)
        n1 = norm_one_vectors(G)
        assert n1 % 2 == 0 and n1 >= 2
        zn = (n1 == 2 * N)
        tot['trace lattice isometric to Z^N'] += zn
        if zn:
            assert det == 1
            zn_numbers['%.5f' % float(r['value'])].append((N, J, pair))
            tot['trace lattice Z^N and pair'] += bool(pair)
            tot['trace lattice Z^N and h has a Salem factor'] += has_sigma
        # --- first step of the continued fraction
        s1, s2 = sx[1], sx[2]
        bb = s2 - s1 * s1
        b2[bb] += 1
        num = fmpz_poly([-s1, 1]) * h - p
        h1_int = all(int(x) % bb == 0 for x in num.coeffs())
        tot['h_1 integral'] += h1_int
        if h1_int and has_sigma:
            tot['h_1 integral and h has a Salem factor: (h, h_1) is a measure for sigma'] += 1
        per_number[r['value'][:12]].append(dict(N=N, J=J, I=I, sigma=sval, q=q, pair=pair, det=det, n1=n1 // 2, b2=bb, atom2=atom2))
    # --- output
    for k in known:
        v = k['value'][:12]
        ms = per_number.get(v, [])
        print('tau = %s (degree %d, produced with an exponent >= 2: %s): %d measures' % (v, k['deg'], k['level1'], len(ms)))
        for m in sorted(ms, key=lambda m: (m['N'], m['J'], str(m['q']))):
            print('     N %2d  J %-12s  h = %s%s   q = %-7s %-9s det %-6d unit vectors %2d  b^2 = %d'
                  % (m['N'], m['J'], ('R[%s] * ' % m['sigma']) if m['sigma'] else '', 'Psi%s' % m['I'],
                     'atom2' if m['atom2'] else str(m['q']), '' if m['pair'] is None else ('pair' if m['pair'] else 'not pair'),
                     m['det'], m['n1'], m['b2']))
    print('totals:', dict(tot))
    print('b^2 = s_2 - s_1^2:', dict(sorted(b2.items())))
    bydeg = collections.defaultdict(lambda: [0, 0, 0])
    for k in known:
        ms = per_number.get(k['value'][:12], [])
        bydeg[k['deg']][0] += 1
        bydeg[k['deg']][1] += len(ms)
        bydeg[k['deg']][2] += (len(ms) > 0)
    print('by degree of the Salem number: (numbers, measures, numbers with a measure):',
          {d: tuple(v) for d, v in sorted(bydeg.items())})
    edges = sorted((v, sorted(s_)) for v, s_ in sig_of.items())
    print('one reflection down (tau: the numbers sigma of its measures):')
    for v, s_ in edges:
        print('     %s: %s' % (v, s_))
    zn_list = sorted(zn_numbers)
    print('numbers with a measure whose trace lattice is Z^N:', [(v, len(zn_numbers[v])) for v in zn_list])
    na = tot['measures'] - tot['measures with an atom at 2']
    expect('measures', tot['measures'], len(rows))
    expect('(q > 0) == (h has a Salem factor), measures without atom at 2', tot['(q > 0) == (h has a Salem factor)'], na)
    expect('(q <= 1/2) == pair', tot['(q <= 1/2) == pair'], na)
    expect('c\' == 1/2 - q', tot['c\' == 1/2 - q'], na)
    expect('characteristic polynomial of s_rho g (measures with m\' >= 2)', tot['det(z - s_rho g) = (z-1)(z+1)^b z^(N-1) h(z+1/z) checked'],
           na - tot['m\' = 1 (identity not checked)'])
    expect('sigma is one of the 47 known numbers and sigma < tau', (tot['sigma among the 47'], tot['sigma < tau']), (tot['h has a Salem factor'],) * 2)
    expect('det of the trace lattice == |Res(p, h)|', tot['det of the trace lattice == |Res(p, h)|'], tot['measures'])
    expect('(q == 1/2) == (P\'(0) > 0)', tot['(q == 1/2) == (P\'(0) > 0)'], na)
    expect('q > 1/2 implies m\' = 2 (observed)', tot['q > 1/2 and m\' = 2'], tot['measures without atom at 2 with q > 1/2'])
    expect('every measure with an atom at 2 has a Salem factor in h', tot['h has a Salem factor'] - tot['q > 0'], tot['measures with an atom at 2'])
    expect('Lehmer: Coxeter polynomial of E10 = Lehmer\'s polynomial; the ten interlacers = E10 minus a vertex; number',
           e10_check(lehmer_h), (True, True, 10))
    quoted = {517: dict(q0=364, qh=13, q1=78, atom=62, zn=158, sig=153, sig41=152),
              307: dict(q0=250, qh=8, q1=49, atom=0, zn=121, sig=57, sig41=57)}
    if tot['measures'] in quoted:
        w = quoted[tot['measures']]
        expect('measures with q <= 0, 0 < q <= 1/2, q > 1/2, an atom at 2',
               (tot['measures without atom at 2 with q <= 0'], tot['measures without atom at 2 with 0 < q <= 1/2'],
                tot['measures without atom at 2 with q > 1/2'], tot['measures with an atom at 2']), (w['q0'], w['qh'], w['q1'], w['atom']))
        expect('trace lattices isometric to Z^N; measures with a Salem factor; of which sigma among the 41',
               (tot['trace lattice isometric to Z^N'], tot['h has a Salem factor'], tot['sigma among the 41 numbers of the exponents >= 2']),
               (w['zn'], w['sig'], w['sig41']))
    expect('the numbers with a trace lattice Z^N are exactly the 14 numbers of McKee and Smyth', zn_list, sorted(MCKEE_SMYTH_14))
    print('ALL CHECKS PASSED' if not FAIL else 'FAILED: %s' % FAIL)
    sys.exit(0 if not FAIL else 1)


if __name__ == '__main__':
    main()
