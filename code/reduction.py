"""Salem's construction, exponents 1 and 2: reduction to the pairs of mass at least 1/2.

Companion program of version 2 of the note "Salem's construction: the exponents one and two of a Pisot
polynomial".  Polynomials are lists of integers, constant term first.  Notation of the note:
   S_m = x^m P + eps P*,  F_(P,m) = 1/2 - x^m P/S_m = 1/2 + sum f_n(P,m) x^n,
   1 + sum psi(n) x^n = S_2/((1 - x) S_1),  psi(n) = 1 + f_n(P,1),  w(n) = -psi(n),
   c = mass of the pair (P,2) at 1,  kappa = 1/(1 - 2c).

Part 1 (exact).  The constants of the proof of Theorem 4 (Lemma 12): the escape states for (N, delta, K) = (35, 0, 5)
        and (60, 2, 7), the two polynomial inequalities for large m, the numerical constants.
Part 2 (exact).  Level lowering (Theorem 3): for every pair (P,1) with f_n(P,1) = 0 for some n >= 2, the function
        G of the proof is computed, the pair (P', m') is extracted and tested: m' >= 2, eps' = -1,
        x^m' P' - P'* = (x - 1) S_1 / gcd(S_1, x^n - 1), P' is a Pisot polynomial (floating point test of the
        roots), same root tau_1 (floating point), mass given by the formula of the theorem.
        Done for the ten pairs of mass < 1/2 of the list of 576 pairs and for the family of Pisot polynomials
        of two_exponents.py.
Part 3 (exact).  The lemmas of the proof of Theorem 4 on the pairs of mass < 1/2 without positive coefficient
        of the same family: the budget identity (floating point), the inequality of Lemma 9 for random test vectors,
        the local lemma (Lemma 10) for intervals, with every step of its proof, and the sharp form of Remark 13
        for sets of pairwise orthogonal roots.
"""
import itertools, json, math, os, random, sys, time
from fractions import Fraction as Fr
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from two_exponents import HEIGHT, load_pairs, polys, sdiv, padd, mass, pisot_root, largest_real_root

# ----------------------------------------------------------------------------------------------- polynomials

def pmul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out

def ptrim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a

def pdivmod(a, b):
    """Division with remainder over Q."""
    a = [Fr(x) for x in ptrim(a)]; b = [Fr(x) for x in ptrim(b)]
    q = [Fr(0)] * max(1, len(a) - len(b) + 1)
    while len(a) >= len(b) and any(a):
        k = len(a) - len(b)
        t = a[-1] / b[-1]
        q[k] = t
        for i, x in enumerate(b):
            a[i + k] -= t * x
        a = ptrim(a) if any(a) else [Fr(0)]
        if a == [Fr(0)]:
            break
    return q, a

def pgcd(a, b):
    a = [Fr(x) for x in ptrim(a)]; b = [Fr(x) for x in ptrim(b)]
    while any(b):
        _, r = pdivmod(a, b)
        a, b = b, (ptrim(r) if any(r) else [Fr(0)])
    return [x / a[-1] for x in a]

def pexact(a, b):
    q, r = pdivmod(a, b)
    assert not any(r), 'division not exact'
    assert all(x.denominator == 1 for x in q)
    return [int(x) for x in q]

def shift_poly(p, h):
    """coefficients of p(h + s) in s"""
    out = [0]
    for c in reversed(p):
        out = padd(pmul(out, [h, 1]), [c])
    return out

# ------------------------------------------------------------------------------------------ Part 1: constants

def A210(N, d, k1, k2):
    A2 = 2 * N * (N - 2) + 2 * (N - 2) * (1 + k1) + (k1 + 2) ** 2
    A1 = 2 * N * (N - 2) * k2 - 2 * (N - 2) * k1 * (k1 + d) - 2 * d * k1 * (k1 + 2)
    A0 = 2 * N * (N - 2) * k2 - 2 * (N - 2) * (1 - d) * k1 * k1 + d * d * k1 * k1
    return A2, A1, A0

def excluded(N, d, k1, k2):
    """True if the local lemma is violated at (k1, k2): A1 > 0 and A1^2 > 4 A2 A0."""
    A2, A1, A0 = A210(N, d, k1, k2)
    return A1 > 0 and A1 * A1 - 4 * A2 * A0 > 0

def families(K):
    """moments (s1, s2) of the finite families of positive integers with s2 <= K"""
    out = set()
    def rec(minv, s1, s2):
        out.add((s1, s2))
        v = minv
        while s2 + v * v <= K:
            rec(v, s1 + v, s2 + v * v); v += 1
    rec(1, 0, 0)
    return sorted(out)

def escape_states(K, mmax):
    st = set()
    for (s1, s2) in families(K):
        for m in range(1, mmax + 1):
            if s2 + m * m > K:
                st.add((s1 + m, s2 + m * m, m))
    return sorted(st)

def part1():
    print('=== Part 1: constants of the proof of Theorem 4 (exact)')
    res = {}
    for (N, d, K, m0) in ((35, 0, 5, 2), (60, 2, 7, 4)):
        fam = families(K)
        es = escape_states(K, 200)
        small = sorted(set((k1, k2) for (k1, k2, m) in es if m <= m0))
        bad = [(k1, k2, m) for (k1, k2, m) in es if not excluded(N, d, k1, k2)]
        mn = {}
        for (k1, k2, m) in es:
            A2, A1, A0 = A210(N, d, k1, k2)
            v = A1 * A1 - 4 * A2 * A0
            if m not in mn or v < mn[m][0]:
                mn[m] = (v, k1, k2)
        print('(N, delta, K) = (%d, %d, %d): %d families with s2 <= K: %s' % (N, d, K, len(fam), fam))
        print('   escape states with m <= %d: %d: %s' % (m0, len(small), small))
        print('   escape states with m <= 200: %d ; not excluded: %d' % (len(set((a, b) for a, b, m in es)), len(bad)))
        print('   smallest A1^2 - 4 A2 A0 for m = 1, 2, 3, 4: %s' % [mn[m] for m in (1, 2, 3, 4)])
        if d == 0:
            ok = all((N * k2 > k1 * k1) and ((N - 2) * (k2 - 4) > (k1 + 2) ** 2) for (k1, k2, m) in es)
            ident = all(A210(N, 0, k1, k2)[1] ** 2 - 4 * A210(N, 0, k1, k2)[0] * A210(N, 0, k1, k2)[2]
                        == 4 * N * (N - 2) * (N * k2 - k1 * k1) * ((N - 2) * (k2 - 4) - (k1 + 2) ** 2) for (k1, k2, m) in es)
            print('   delta = 0: N k2 > k1^2 and (N-2)(k2-4) > (k1+2)^2 at all of them: %s ; factorisation of the discriminant: %s' % (ok, ident))
        res['%d_%d_%d' % (N, d, K)] = dict(families=fam, small=small, n_states=len(set((a, b) for a, b, m in es)), bad=len(bad),
                                           min_disc={str(m): mn[m] for m in (1, 2, 3, 4)})
    for (d, K) in ((0, 5), (2, 7)):
        ok = [N for N in range(10, 121) if all(excluded(N, d, k1, k2) for (k1, k2, m) in escape_states(K, 200))]
        print('delta = %d, K = %d: all escape states with m <= 200 are excluded exactly for %d <= N <= 120 (tested 10..120): %s' % (
            d, K, ok[0], ok == list(range(ok[0], 121))))
        res['range_%d_%d' % (d, K)] = (ok[0], ok[-1])
    # large m
    D0 = [-(33 * 4) - 49, -14, 32]                         # 33 (m^2 - 4) - (m + 7)^2
    print('delta = 0, N = 35, K = 5, m >= 3:  33(m^2-4) - (m+7)^2 at m = 3 + s:', shift_poly(D0, 3))
    N, K = 60, 7
    m2 = [0, 0, 1]; mK = [K, 1]; mK2 = [K + 2, 1]
    inner = padd([x * (N - 2) for x in m2], [-x for x in pmul(mK, mK2)])            # (N-2) m^2 - (m+K)(m+K+2)
    lhs = [N * x for x in pmul(inner, inner)]
    f1 = padd([(N - 2) * K, 0, N - 2], pmul(mK, mK))                                # (N-2)(m^2+K) + (m+K)^2
    f2 = padd(padd([2 * N * (N - 2)], [2 * (N - 2) * (K + 1), 2 * (N - 2)]), pmul(mK2, mK2))
    D = padd(lhs, [-2 * x for x in pmul(f1, f2)])
    print('delta = 2, N = 60, K = 7, m >= 5:  I(m) = 58 m^2 - (m+7)(m+9) at m = 5 + s:', shift_poly(inner, 5))
    print('   D(m) = 60 I(m)^2 - 2 [58 (m^2+7) + (m+7)^2] [6960 + 116 (m+8) + (m+9)^2] at m = 5 + s:', ptrim(shift_poly(D, 5)))
    res['D0_shift'] = shift_poly(D0, 3); res['I_shift'] = shift_poly(inner, 5); res['D_shift'] = ptrim(shift_poly(D, 5))
    t0 = Fr(203, 200)
    c1 = t0 ** 35 < 2
    c2 = t0 ** 60 * (1 - t0 ** -35) < 1
    c3 = t0 ** 61 * (1 - t0 ** -35) >= 1
    print('(203/200)^35 = %.6f < 2: %s ;  (203/200)^60 (1 - (200/203)^35) = %.6f < 1: %s ;  with 61: %.6f >= 1: %s' % (
        float(t0 ** 35), c1, float(t0 ** 60 * (1 - t0 ** -35)), c2, float(t0 ** 61 * (1 - t0 ** -35)), c3))
    res['numeric'] = [c1, c2, c3]
    return res

# ------------------------------------------------------------------------------------- Part 2: level lowering

def coeffs_f1(c, N):
    """f_0 = 1, f_1, ..., f_N for the pair (P,1)."""
    eps, S1, S2 = polys(c)
    g1 = sdiv([0] + c, S1, N)
    return [1] + [-g1[j] for j in range(1, N + 1)]

def mass1(c):
    """mass at 1 of F_(P,1) (None if (P,1) produces no number)."""
    k = len(c) - 1
    eps = 1 if c[0] > 0 else -1
    if eps == 1:
        return Fr(0)
    mc = Fr(k) - 2 * Fr(sum(i * ci for i, ci in enumerate(c)), sum(c))
    if mc >= 1:
        return None
    return 1 / (2 * (1 - mc))

def lower(c, nmax=60):
    """Level lowering for the pair (P,1).  Returns None if no f_n vanishes for 2 <= n <= nmax."""
    eps, S1, S2 = polys(c)
    k = len(c) - 1
    f = coeffs_f1(c, nmax)
    ns = [n for n in range(2, nmax + 1) if f[n] == 0]
    if not ns:
        return None
    n = ns[0]
    xn1 = [-1] + [0] * (n - 1) + [1]
    g = pgcd(S1, xn1)
    T = pexact(S1, g)
    Sp = pmul([-1, 1], T)                                      # S' = (x - 1) S_1 / gcd(S_1, x^n - 1)
    Dp = len(Sp) - 1
    L = Dp + 12
    f = coeffs_f1(c, L + n + 2)
    fa = lambda j: f[abs(j)]
    s0p = sum((n - abs(d)) * fa(d) for d in range(-(n - 1), n))
    s = [sum((n - abs(d)) * fa(kk + d) for d in range(-(n - 1), n)) + 1 - s0p for kk in range(0, L + 1)]
    ok = dict(n=n)
    ok['s0'] = (s[0] == 1); ok['s1'] = (s[1] == 0)
    num = [-x for x in pmul(Sp, [0] + s[1:])][:L + 1]          # - S' (G - 1/2), truncated
    ok['polynomial'] = all(v == 0 for v in num[Dp + 1:L + 1]) and num[Dp] == 1
    m = next(i for i, v in enumerate(num) if v != 0)
    Pp = num[m:Dp + 1]
    ok['m'] = m
    ok['Pp'] = Pp
    Sm = padd([0] * m + Pp, [-x for x in Pp[::-1]])
    ok['S'] = (ptrim(Sm) == ptrim(Sp)) and Pp[0] < 0
    ok['pisot'] = pisot_root(Pp) is not None
    t1 = largest_real_root(S1); tp = largest_real_root(Sp)
    ok['tau1'] = t1
    ok['same_tau'] = (tp is not None and t1 is not None and abs(tp - t1) < 1e-7 * max(1.0, t1))
    c1 = mass1(c)
    cf = n * n * c1 + Fr(1 - n, 2) - sum((n - d) * f[d] for d in range(1, n))
    kp = len(Pp) - 1
    mcp = Fr(kp) - 2 * Fr(sum(i * ci for i, ci in enumerate(Pp)), sum(Pp))
    ok['mass_formula'] = cf
    ok['mass'] = (m > mcp) and (1 / (2 * (m - mcp)) == cf)
    ok['mass_ge'] = (cf >= Fr(n - 1, 2))
    ok['all'] = all(ok[key] for key in ('s0', 's1', 'polynomial', 'S', 'pisot', 'same_tau', 'mass', 'mass_ge')) and m >= 2
    return ok

def family():
    """The Pisot polynomials of two_exponents.py, with the type of the pair (P,2)."""
    for k, h in HEIGHT.items():
        for low in itertools.product(range(-h, h + 1), repeat=k):
            c = list(low) + [1]
            if pisot_root(c) is None:
                continue
            kind, cm = mass(c)
            yield c, kind, cm

def part2(fam):
    print('=== Part 2: level lowering (Theorem 3)')
    pairs = load_pairs()
    rows = []
    for idx, (c, th) in enumerate(pairs):
        kind, cm = mass(c)
        if kind != 'C':
            continue
        r = lower(c)
        rows.append((idx, cm, r))
        print('   pair %3d  c = %-5s n = %d  m\' = %d  mass of (P\',m\') = %-5s  tau_1 = %.6f  all tests: %s  P\' = %s' % (
            idx, cm, r['n'], r['m'], r['mass_formula'], r['tau1'], r['all'], r['Pp']))
    print('the ten pairs of mass < 1/2 of the list: all tests passed for %d of %d' % (sum(1 for _, _, r in rows if r['all']), len(rows)))
    plist = [p for p, th in pairs]
    inlist = [(i, plist.index(r['Pp']) if r['Pp'] in plist else None) for i, cm, r in rows if r['m'] == 2]
    print('   the pairs (P\',2) found: position in the list of 576 pairs:', inlist)
    npos = nok = 0
    byn = {}; bym = {}; minmass = None; fails = []
    eq_half = 0
    for (c, kind, cm) in fam:
        if kind != 'C':
            continue
        f = coeffs_f1(c, 60)
        if not any(f[n] == 0 for n in range(2, 61)):
            continue
        npos += 1
        r = lower(c)
        if r['all']:
            nok += 1
        else:
            fails.append((c, {k_: v for k_, v in r.items() if k_ != 'Pp'}))
        byn[r['n']] = byn.get(r['n'], 0) + 1
        bym[r['m']] = bym.get(r['m'], 0) + 1
        if minmass is None or r['mass_formula'] < minmass[0]:
            minmass = (r['mass_formula'], c, r['n'])
        if r['mass_formula'] == Fr(1, 2):
            eq_half += 1
    print('family: pairs (P,2) of mass < 1/2 with some psi(n) = 1 (n <= 60): %d ; all tests passed: %d' % (npos, nok))
    print('   first n with f_n(P,1) = 0:', dict(sorted(byn.items())), '  exponent m\':', dict(sorted(bym.items())))
    print('   smallest mass of (P\',m\'): %s for P = %s, n = %d ; pairs with mass exactly 1/2: %d' % (minmass[0], minmass[1], minmass[2], eq_half))
    for x in fails[:5]:
        print('   FAILURE:', x)
    return dict(ten=[(i, str(cm), r['n'], r['m'], str(r['mass_formula']), r['all'], r['Pp']) for i, cm, r in rows],
                family_positive=npos, family_ok=nok, by_n=byn, by_m=bym, min_mass=(str(minmass[0]), minmass[1], minmass[2]), mass_half=eq_half)

# ------------------------------------------------------------------- Part 3: pairs without positive coefficient

def chain(w, N, d, x, k1, k2, kap, t):
    """The steps of the proof of the local lemma for X = {0, ..., N-1}, the point x and one t >= 0 (exact)."""
    X = list(range(N))
    beta = (k1 + t) / N
    n = {y: w[x - y] for y in X}
    g = {y: n[y] - beta for y in X}
    s = dict(g); s[x] = t
    pts = X + [x]
    psi = lambda u, v: 2 if u == v else -w[abs(u - v)]
    Q = sum(s[u] * s[v] * psi(u, v) for u in pts for v in pts)
    q = t * t - k2 * t + k2 + (k1 + t) * ((k1 + 1) * t - (1 - d) * k1) / N
    ok1 = (sum(s.values()) == 0) and (Q <= 2 * q)
    lin = sum(sum(s[u] * psi(u, y) for u in pts) for y in X)             # sum over y in X of <xi, alpha_y>
    ok2 = abs(lin) <= (k1 + 2) * t + d * k1
    DX = sum(w[abs(y - z)] for y in X for z in X if y != z)
    ok3 = Q * (2 * N - DX - kap * N * N) <= lin * lin and (2 * N - DX - kap * N * N) < 0
    ok4 = Q >= -lin * lin / (N * (N - 2))
    A2, A1, A0 = A210(N, d, k1, k2)
    ok5 = (2 * N * (N - 2) * q + ((k1 + 2) * t + d * k1) ** 2 == A2 * t * t - A1 * t + A0) and (A2 * t * t - A1 * t + A0 >= 0)
    return ok1 and ok2 and ok3 and ok4 and ok5


def part3(fam):
    print('=== Part 3: pairs of mass < 1/2 without positive coefficient (lemmas of the proof of Theorem 4)')
    random.seed(20261218)
    NW = 70
    cnt = dict(pairs=0, L=0, L_fail=0, sharp=0, sharp_fail=0, sharp_equal=0, lem7=0, lem7_active=0, lem7_fail=0, chain=0, chain_fail=0)
    budget = 0.0; nbud = 0
    min_tau2 = None
    for (c, kind, cm) in fam:
        if kind != 'C':
            continue
        eps, S1, S2 = polys(c)
        om = padd(S1, [0] + [-x for x in S1])
        psi = sdiv(S2, om, NW)
        if any(v > 0 for v in psi[1:]):
            continue
        # no positive coefficient among the first NW; decided as in two_exponents.py (growth)
        w = [0] + [-v for v in psi[1:]]
        cnt['pairs'] += 1
        kap = 1 / (1 - 2 * cm)
        t1 = largest_real_root(S1); t2 = largest_real_root(S2)
        if min_tau2 is None or t2 < min_tau2[0]:
            min_tau2 = (t2, t1, c)
        if t2 / t1 > 1.5:
            nbud += 1
            budget = max(budget, abs(sum(w[n] * t2 ** (-n) for n in range(1, NW + 1)) - 1))
        Wf = lambda u, v: 2 if u == v else -w[abs(u - v)]
        # Lemma 9: reverse Cauchy-Schwarz for the form G - kappa J, with the vector 1_X
        for trial in range(6):
            R = random.randint(6, 14)
            Nn = random.randint(3, min(7, R - 1))
            pts = random.sample(range(R), Nn + 1)
            G = [[Fr(Wf(u, v)) for v in pts] for u in pts]
            u1 = [1] * Nn + [0]
            def B(s, t):
                return sum(s[i] * G[i][j] * t[j] for i in range(Nn + 1) for j in range(Nn + 1)) - kap * sum(s) * sum(t)
            buu = B(u1, u1)
            assert buu < 0
            for rep in range(4):
                s = [random.randint(-3, 3) for _ in pts]
                cnt['L'] += 1
                if B(s, s) * buu > B(s, u1) ** 2:
                    cnt['L_fail'] += 1
        # sharp form for pairwise orthogonal roots: (N - 2(1 - 2c)) (k2 - 4) <= (k1 + 2)^2 when k2 > 4
        X = [0]
        for y in range(1, 40):
            if all(w[abs(y - z)] == 0 for z in X):
                X.append(y)
        Nn = len(X)
        if Nn >= 2:
            for x in range(-25, 65):
                if x in X or max(abs(x - y) for y in X) > NW:
                    continue
                k1 = sum(w[abs(x - y)] for y in X); k2 = sum(w[abs(x - y)] ** 2 for y in X)
                if k2 > 4:
                    cnt['sharp'] += 1
                    lhs = (Nn - 2 * (1 - 2 * cm)) * (k2 - 4); rhs = (k1 + 2) ** 2
                    if lhs > rhs: cnt['sharp_fail'] += 1
                    if lhs == rhs: cnt['sharp_equal'] += 1
        # the local lemma for intervals, and the steps of its proof for one value of t
        for Nn in range(3, 13):
            X = list(range(Nn))
            d = max(sum(w[abs(y - z)] for z in X if z != y) for y in X)
            for x in range(Nn, Nn + 30):
                k1 = sum(w[x - y] for y in X); k2 = sum(w[x - y] ** 2 for y in X)
                if k1 == 0 or d > 2 * (k1 + 2):
                    continue
                cnt['lem7'] += 1
                A2, A1, A0 = A210(Nn, d, k1, k2)
                if (x + Nn) % 7 == 0:
                    cnt['chain'] += 1
                    if not chain(w, Nn, d, x, k1, k2, kap, Fr(random.randint(0, 40), random.randint(1, 8))):
                        cnt['chain_fail'] += 1
                if A1 > 0:
                    cnt['lem7_active'] += 1
                    if A1 * A1 > 4 * A2 * A0:
                        cnt['lem7_fail'] += 1
    print('pairs without positive coefficient:', cnt['pairs'])
    print('budget identity sum w(n) tau_2^-n = 1 (70 terms, pairs with tau_2 > 1.5 tau_1: %d): largest error %.2e' % (nbud, budget))
    print('inequality of Lemma 9 (reverse Cauchy-Schwarz with the exact kappa): %d instances, failures %d' % (cnt['L'], cnt['L_fail']))
    print('sharp form for orthogonal roots (Remark 13): %d instances with k2 > 4, failures %d, equalities %d' % (cnt['sharp'], cnt['sharp_fail'], cnt['sharp_equal']))
    print('local lemma (Lemma 10) for intervals: %d instances, %d with A1 > 0, failures %d' % (cnt['lem7'], cnt['lem7_active'], cnt['lem7_fail']))
    print('steps of the proof of the local lemma (exact, one random t >= 0 per instance): %d instances, failures %d' % (cnt['chain'], cnt['chain_fail']))
    print('smallest tau_2: %.5f (tau_1 = %.5f, P = %s)' % min_tau2)
    cnt['budget'] = budget; cnt['min_tau2'] = min_tau2
    return cnt


if __name__ == '__main__':
    t0 = time.time()
    r1 = part1()
    fam = list(family())
    print('family: %d Pisot polynomials (%d s)' % (len(fam), time.time() - t0))
    r2 = part2(fam)
    r3 = part3(fam)
    print('seconds:', round(time.time() - t0))
    json.dump(dict(part1=r1, part2=r2, part3=r3), open(os.path.join(HERE, 'out', 'reduction.json'), 'w'), default=str)