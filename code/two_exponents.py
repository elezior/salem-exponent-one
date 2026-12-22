"""Checks and tables for the note "Salem's construction: the exponents one and two of a Pisot polynomial"
(18 December 2026).

Notation.  P: Pisot polynomial, coefficients with the constant term first; eps = sgn P(0); P* = x^k P(1/x);
S_m = x^m P + eps P*;   F_(P,m) = 1/2 - x^m P / S_m = 1/2 + sum_{n>=1} f_n(P,m) x^n;
H = (1 - x) S_1 / S_2 = 1 + sum_{n>=1} phi(n) x^n;    1/H = 1 + sum_{n>=1} psi(n) x^n.
All these series have integer coefficients because S_m(0) = eps = +-1.
For eps = -1: m_c = k - 2 P'(1)/P(1); (P, m) has a root > 1 iff m > m_c; mass at 1 of (P, 2): c = 1/(2(2 - m_c)).
For eps = +1: every (P, m) has a root > 1 and c = 0.

Part A.  The 576 pairs (P, 2) with 203/200 <= tau <= 13/10 of the earlier papers.  Exact checks, 1 <= n <= NA:
   (a) psi(n) = 1 + f_n(P,1);
   (b) phi(1) = |P(0)| - 1;
   (c) phi(n) = 2 f_n - f_(n+1) - f_(n-1), with f = f(P,2) and f_0 = 1;
   (d) psi(n) <= 1 for the pairs of mass < 1/2;
   and the list of the pairs of mass < 1/2 with the first n such that psi(n) = 1.
Part B.  Pisot polynomials found by brute force: monic integer polynomials of degree k and height at most
   HEIGHT[k], with P(0) != 0, not reciprocal, exactly one root of modulus > 1 (real, > 1) and no root within
   1e-7 of the unit circle (floating point roots; such a polynomial is irreducible).  For each: the mass of
   (P, 2) (exact), and for mass < 1/2 the coefficients psi(n) (exact integers) until psi(n) > 0 or
   -psi(n) > 10^14.  In the second case no later coefficient is positive: psi(n) <= psi(n0) + 4 + 4a for
   n >= n0, where a (at most 40 here) is the weight of the root tau_1 of S_1 in psi.  Checks (a), (b) again.

Usage: python two_exponents.py        Output: out/two_exponents.json
"""
import itertools, json, math, os, time
from fractions import Fraction as Fr
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def load_pairs():
    """The 576 pairs (P, 2) of the earlier papers, in their order: (coefficients of P, tau as a string)."""
    out = []
    for name in ('m2_9over8_6over5.json', 'm2_6over5_13over10.json'):
        for r in json.load(open(os.path.join(HERE, 'out', name)))['inside']:
            out.append((list(r['P']), r['theta_m']))
    return out

NA = 80
HEIGHT = {2: 40, 3: 9, 4: 5, 5: 4, 6: 3, 7: 2, 8: 2, 9: 1, 10: 1, 11: 1, 12: 1}


def padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def sdiv(num, den, N):
    """First N + 1 coefficients of num/den (integer power series, den[0] = +-1)."""
    assert den[0] in (1, -1)
    out = []
    ld = len(den)
    for n in range(N + 1):
        s = (num[n] if n < len(num) else 0) - sum(den[j] * out[n - j] for j in range(1, min(n, ld - 1) + 1))
        out.append(s * den[0])
    return out


def polys(c):
    eps = 1 if c[0] > 0 else -1
    Pst = [eps * x for x in c[::-1]]
    S1 = padd([0] + c, Pst)
    S2 = padd([0, 0] + c, Pst)
    return eps, S1, S2


def mass(c):
    """('no root', None) or (type, c) for the pair (P, 2)."""
    k = len(c) - 1
    eps = 1 if c[0] > 0 else -1
    if eps == 1:
        return 'C', Fr(0)
    P1 = sum(c)
    dP1 = sum(i * ci for i, ci in enumerate(c))
    mc = Fr(k) - 2 * Fr(dP1, P1)
    if mc >= 2:
        return 'no root', None
    cm = 1 / (2 * (2 - mc))
    return ('A' if cm > Fr(1, 2) else 'B' if cm == Fr(1, 2) else 'C'), cm


def identities(c, N):
    """Returns (ok_a, ok_b, ok_c, psi[1..N], phi[1..N])."""
    eps, S1, S2 = polys(c)
    one_minus_x_S1 = padd(S1, [0] + [-x for x in S1])
    psi = sdiv(S2, one_minus_x_S1, N + 1)
    phi = sdiv(one_minus_x_S1, S2, N + 1)
    g1 = sdiv([0] + c, S1, N + 1)                    # x P / S_1 ;  f_n(P,1) = - g1[n]
    g2 = sdiv([0, 0] + c, S2, N + 2)                 # x^2 P / S_2 ; f_n(P,2) = - g2[n]
    f1 = [None] + [-g1[n] for n in range(1, N + 2)]
    f2 = [1] + [-g2[n] for n in range(1, N + 3)]
    ok_a = all(psi[n] == 1 + f1[n] for n in range(1, N + 1))
    ok_b = (phi[1] == abs(c[0]) - 1)
    ok_c = all(phi[n] == 2 * f2[n] - f2[n + 1] - f2[n - 1] for n in range(1, N + 1))
    return ok_a, ok_b, ok_c, psi[1:N + 1], phi[1:N + 1]


def largest_real_root(c):
    rts = np.roots(c[::-1])
    re = [z.real for z in rts if abs(z.imag) < 1e-8 and z.real > 1 + 1e-9]
    return max(re) if re else None


def pisot_root(c):
    k = len(c) - 1
    if c[0] == 0 or sum(c) >= 0:
        return None
    pm1 = sum(ci if i % 2 == 0 else -ci for i, ci in enumerate(c))
    if pm1 == 0 or (pm1 > 0) != (k % 2 == 0):
        return None
    rc = c[::-1]
    if rc == c or rc == [-x for x in c]:
        return None
    rts = np.roots(rc)
    mod = np.abs(rts)
    if np.any(np.abs(mod - 1) <= 1e-7):
        return None
    big = rts[mod > 1]
    if len(big) != 1 or abs(big[0].imag) > 1e-9 or big[0].real <= 1:
        return None
    return float(big[0].real)


def part_a():
    print('=== Part A: the 576 pairs with exponent 2 and 203/200 <= tau <= 13/10')
    pairs = load_pairs()
    na = nb = nc = nd = 0
    kinds = {}
    cpairs = []
    p0 = {}
    for idx, (c, th) in enumerate(pairs):
        kind, cm = mass(c)
        kinds[kind] = kinds.get(kind, 0) + 1
        ok_a, ok_b, ok_c, psi, phi = identities(c, NA)
        na += ok_a; nb += ok_b; nc += ok_c
        p0[abs(c[0])] = p0.get(abs(c[0]), 0) + 1
        if kind == 'C':
            nd += all(v <= 1 for v in psi)
            eps, S1, S2 = polys(c)
            firsts = [n + 1 for n, v in enumerate(psi) if v == 1]
            cpairs.append(dict(i=idx, c=str(cm), eps=eps, P0=abs(c[0]), first_one=firsts[0] if firsts else None,
                               tau1=largest_real_root(S1), tau2=float(th), positive=sum(1 for v in psi if v > 0)))
    n = len(pairs)
    print('pairs:', n, ' by mass (A: c > 1/2, B: c = 1/2, C: c < 1/2):', kinds)
    print('(a) psi(n) = 1 + f_n(P,1) for 1 <= n <= %d:' % NA, na, 'of', n)
    print('(b) phi(1) = |P(0)| - 1:', nb, 'of', n, '  values of |P(0)|:', p0)
    print('(c) phi(n) = 2 f_n - f_(n+1) - f_(n-1) for 1 <= n <= %d:' % NA, nc, 'of', n)
    print('(d) psi(n) <= 1 for 1 <= n <= %d, pairs of mass < 1/2:' % NA, nd, 'of', len(cpairs))
    print('pairs of mass < 1/2: index, c, eps, |P(0)|, tau_1, tau_2, first n with psi(n) = 1, tau_1^n')
    for q in cpairs:
        n1 = q['first_one']
        print('   %3d  c = %-5s eps %+d  |P(0)| %d  tau_1 %.6f  tau_2 %.6f  n = %s  tau_1^n = %s' % (
            q['i'], q['c'], q['eps'], q['P0'], q['tau1'], q['tau2'], n1, ('%.6f' % q['tau1'] ** n1) if n1 else '-'))
    return dict(n=n, kinds=kinds, a=na, b=nb, c=nc, d=nd, cpairs=cpairs)


def part_b():
    print('=== Part B: Pisot polynomials of small degree and height')
    t0 = time.time()
    tab = {}
    amax = 0.0
    bad_a = bad_b = 0
    smallest = []
    for k, h in HEIGHT.items():
        row = dict(height=h, pisot=0, A=0, B=0, C=0, noroot=0, Cpos=0, Cnone=0, min_tau2_none=None, P_min=None)
        for low in itertools.product(range(-h, h + 1), repeat=k):
            c = list(low) + [1]
            if pisot_root(c) is None:
                continue
            row['pisot'] += 1
            kind, cm = mass(c)
            if kind == 'no root':
                row['noroot'] += 1
                continue
            row[kind] += 1
            ok_a, ok_b, ok_c, psi, phi = identities(c, 30)
            bad_a += (not ok_a); bad_b += (not ok_b)
            if kind != 'C':
                continue
            eps, S1, S2 = polys(c)
            D = padd(S1, [0] + [-x for x in S1])
            K = [1]
            pos = None
            for n in range(1, 20001):
                s = (S2[n] if n < len(S2) else 0) - sum(D[j] * K[n - j] for j in range(1, min(n, len(D) - 1) + 1))
                v = s * D[0]
                K.append(v)
                if v > 0:
                    pos = n
                    break
                if -v > 10 ** 14:
                    break
            else:
                raise RuntimeError('undecided: %r' % c)
            if pos is not None:
                row['Cpos'] += 1
                continue
            row['Cnone'] += 1
            t1 = largest_real_root(S1); t2 = largest_real_root(S2)
            nn = len(K) - 1
            a = math.exp(math.log(-K[nn]) - nn * math.log(t1))
            amax = max(amax, a)
            if row['min_tau2_none'] is None or t2 < row['min_tau2_none']:
                row['min_tau2_none'] = t2; row['P_min'] = c
            smallest.append((t2, t1, c, [int(x) for x in K[1:11]]))
        tab[k] = row
    print('seconds:', round(time.time() - t0))
    print('degree  height  Pisot   A     B     C   no root | mass < 1/2: with a positive coefficient, without | smallest tau_2 without')
    tot = dict(pisot=0, A=0, B=0, C=0, noroot=0, Cpos=0, Cnone=0)
    for k, r in tab.items():
        for key in tot:
            tot[key] += r[key]
        print('%4d   %4d   %5d %5d %5d %5d %5d   | %5d %5d | %s' % (k, r['height'], r['pisot'], r['A'], r['B'], r['C'], r['noroot'],
              r['Cpos'], r['Cnone'], ('%.5f' % r['min_tau2_none']) if r['min_tau2_none'] else '-'))
    print('total         %5d %5d %5d %5d %5d   | %5d %5d' % (tot['pisot'], tot['A'], tot['B'], tot['C'], tot['noroot'], tot['Cpos'], tot['Cnone']))
    print('identity (a) fails for', bad_a, 'pairs; identity (b) fails for', bad_b, 'pairs (all pairs with a root, 1 <= n <= 30)')
    print('largest weight a among the pairs without positive coefficient: %.3f' % amax)
    smallest.sort(key=lambda t: t[0])
    ratio = min(math.log(t2) / math.log(t1) ** (2.0 / 3.0) for t2, t1, c, ps in smallest)
    print('pairs without positive coefficient: smallest value of log(tau_2) / log(tau_1)^(2/3): %.4f ; smallest tau_1: %.5f' % (ratio, min(t1 for t2, t1, c, ps in smallest)))
    print('pairs of mass < 1/2 without positive coefficient, smallest tau_2:')
    for t2, t1, c, ps in smallest[:8]:
        print('   tau_2 %.5f  tau_1 %.5f  P %s  psi(1..10) %s' % (t2, t1, c, ps))
    return dict(table={str(k): {a: (b if a != 'P_min' else b) for a, b in r.items()} for k, r in tab.items()}, total=tot,
                bad_a=bad_a, bad_b=bad_b, amax=amax, smallest=[(t2, t1, c, ps) for t2, t1, c, ps in smallest[:20]])


def example():
    print('=== Example: P = x^2 - 5x + 3')
    c = [3, -5, 1]
    eps, S1, S2 = polys(c)
    D = padd(S1, [0] + [-x for x in S1])
    psi = sdiv(S2, D, 14)[1:]
    t = (3 + 5 ** 0.5) / 2
    closed = [1 + 1.8 * (-1) ** n - 0.4 * (t ** n + t ** (-n)) for n in range(1, 15)]
    print('S_1 =', S1, ' S_2 =', S2, ' (constant term first)')
    print('psi(1..14) =', psi)
    print('closed form 1 + (9/5)(-1)^n - (2/5)(t^n + t^-n), t = (3 + sqrt 5)/2: max error', max(abs(a - b) for a, b in zip(psi, closed)))


if __name__ == '__main__':
    ra = part_a()
    example()
    rb = part_b()
    json.dump(dict(part_a=ra, part_b=rb), open(os.path.join(HERE, 'out', 'two_exponents.json'), 'w'))
