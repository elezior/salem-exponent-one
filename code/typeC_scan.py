"""Pairs (P, 2) of mass less than 1/2 ("type C") and their positive coefficients (18 December 2026).

Question: does a pair (P, 2) with mass c < 1/2 at the point 1 always have
a positive coefficient psi(n), n >= 1, where 1 + sum psi(n) x^n = S_2(x) / ((1 - x) S_1(x)),
S_m = x^m P + eps P*, eps = sgn P(0)?  (psi(n) = <v_0, V^n v_0>, V = s_0 U.)

Pisot polynomials are found by brute force: monic integer polynomials of small degree and height with exactly
one root outside the closed unit disc (real, > 1), no root within 1e-7 of the unit circle, P(0) != 0, not
reciprocal.  Such a polynomial is irreducible (a monic integer factor with all its roots in the open disc would
have constant term 0).

For eps = -1: m_c = k - 2 P'(1)/P(1); (P, 2) produces iff m_c < 2; c = 1/(2 (2 - m_c)).  For eps = +1: c = 0.
Type C: c < 1/2.

Usage: python typeC_scan.py [quick]      Output: out/typeC_scan.json
"""
import itertools, json, math, sys, time
from fractions import Fraction as Fr
import numpy as np


def pisot_root(c):
    """c: coefficients, ascending, monic.  Returns theta if c is a Pisot polynomial (not reciprocal), else None."""
    k = len(c) - 1
    if c[0] == 0:
        return None
    if sum(c) >= 0:                                   # P(1) < 0
        return None
    pm1 = sum(ci if i % 2 == 0 else -ci for i, ci in enumerate(c))
    if (pm1 > 0) != (k % 2 == 0) or pm1 == 0:         # no real root <= -1
        return None
    rc = c[::-1]
    if rc == c or rc == [-x for x in c]:
        return None
    rts = np.roots(rc)
    mod = np.abs(rts)
    if np.any(np.abs(mod - 1) <= 1e-7):
        return None
    big = rts[mod > 1]
    if len(big) != 1:
        return None
    z = big[0]
    if abs(z.imag) > 1e-9 or z.real <= 1:
        return None
    return float(z.real)


def padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def largest_real_root(c):
    rts = np.roots(c[::-1])
    re = [z.real for z in rts if abs(z.imag) < 1e-8 and z.real > 1 + 1e-9]
    return max(re) if re else None


def analyse(c, nmax=6000):
    k = len(c) - 1
    eps = 1 if c[0] > 0 else -1
    P1 = sum(c)
    dP1 = sum(i * ci for i, ci in enumerate(c))
    mc = Fr(k) - 2 * Fr(dP1, P1)
    if eps == -1 and mc >= 2:
        return dict(kind='no root')                    # flat or critical: no Salem number with exponent 2
    cm = Fr(0) if eps == 1 else 1 / (2 * (2 - mc))
    if cm >= Fr(1, 2):
        return dict(kind='A' if cm > Fr(1, 2) else 'B')
    Pst = c[::-1]
    S1 = padd([0] + c, [eps * x for x in Pst])
    S2 = padd([0, 0] + c, [eps * x for x in Pst])
    D = padd(S1, [0] + [-x for x in S1])               # (1 - x) S_1
    K = [1]
    first_pos = None
    decided = False
    ld = len(D)
    for n in range(1, nmax + 1):
        s = (S2[n] if n < len(S2) else 0) - sum(D[j] * K[n - j] for j in range(1, min(n, ld - 1) + 1))
        v = s * D[0]                                   # D[0] = eps = +-1
        K.append(v)
        if v > 0 and first_pos is None:
            first_pos = n
            decided = True
            break
        if -v > 10 ** 14:
            decided = True
            break
    t1 = largest_real_root(S1)
    t2 = largest_real_root(S2)
    out = dict(kind='C', c=str(cm), eps=eps, first_pos=first_pos, decided=decided, tau1=t1, tau2=t2,
               psi=[int(x) for x in K[1:13]], nterms=len(K) - 1)
    if decided and first_pos is None and t1 and t2:
        # weight a of tau_1: psi(n) ~ -a (tau_1^n + tau_1^-n); kappa_0 = 1/(1 - 2c)
        nn = len(K) - 1
        l1 = math.log(t1); L = math.log(t2)
        a = math.exp(math.log(-K[nn]) - nn * l1)
        k0 = float(1 / (1 - 2 * cm))
        out.update(a=a, kappa0=k0, ratio=a * l1 * l1 / L ** 3, expo=L / l1 ** (2.0 / 3.0),
                   S=[int(-sum(K[1:N])) for N in (5, 10, 20, 40) if N <= nn])
        # Fejer bound a >= (kappa0 N - 2) / (2 N C_N), C_N = Fejer mean of cosh(n l1)
        fb = 0.0
        for N in range(1, min(200, int(40 / l1) + 2)):
            CN = (1 + 2 * sum((1 - j / N) * math.cosh(j * l1) for j in range(1, N))) / N
            fb = max(fb, (k0 * N - 2) / (2 * N * CN))
        out['fejer_lower_bound_for_a'] = fb
    return out


def candidates(quick):
    if quick:
        spec = {2: 12, 3: 5, 4: 3, 5: 2, 6: 2, 7: 1, 8: 1}
    else:
        spec = {2: 40, 3: 9, 4: 5, 5: 4, 6: 3, 7: 2, 8: 2, 9: 1, 10: 1, 11: 1, 12: 1}
    for k, h in spec.items():
        rng = range(-h, h + 1)
        for low in itertools.product(rng, repeat=k):
            yield list(low) + [1]


def main():
    quick = len(sys.argv) > 1 and sys.argv[1] == 'quick'
    t0 = time.time()
    counts = {}
    rows = []
    npis = 0
    for c in candidates(quick):
        th = pisot_root(c)
        if th is None:
            continue
        npis += 1
        a = analyse(c)
        counts[a['kind']] = counts.get(a['kind'], 0) + 1
        if a['kind'] == 'C':
            a['P'] = c
            a['theta'] = th
            rows.append(a)
    json.dump(rows, open('out/typeC_scan%s.json' % ('_quick' if quick else ''), 'w'))
    print('Pisot polynomials found:', npis, ' seconds:', round(time.time() - t0))
    print('by kind for exponent 2:', counts)
    und = [a for a in rows if not a['decided']]
    pos = [a for a in rows if a['first_pos'] is not None]
    uns = [a for a in rows if a['decided'] and a['first_pos'] is None]
    print('type C pairs:', len(rows), ' with a positive coefficient:', len(pos), ' without:', len(uns), ' undecided:', len(und))
    print('type C by eps:', {e: sum(1 for a in rows if a['eps'] == e) for e in (1, -1)},
          ' without positive coefficient by eps:', {e: sum(1 for a in uns if a['eps'] == e) for e in (1, -1)})
    for name, lst in (('WITHOUT positive coefficient', uns), ('with a positive coefficient', pos)):
        good = [a for a in lst if a['tau2'] is not None]
        if not good:
            continue
        good.sort(key=lambda a: a['tau2'])
        print('--- type C pairs', name, ': smallest tau_2')
        for a in good[:12]:
            print('   tau2 %.6f  tau1 %s  c %s  eps %+d  deg %d  P %s  psi %s' % (
                a['tau2'], ('%.6f' % a['tau1']) if a['tau1'] else 'none', a['c'], a['eps'], len(a['P']) - 1, a['P'], a['psi'][:8]))
    if uns:
        g = [a for a in uns if a['tau1'] and a['tau2']]
        print('without positive coefficient: min tau2 %.6f ; min tau1 %.6f ; min log(tau2)/log(tau1) %.4f ; max %.4f' % (
            min(a['tau2'] for a in g), min(a['tau1'] for a in g),
            min(math.log(a['tau2']) / math.log(a['tau1']) for a in g), max(math.log(a['tau2']) / math.log(a['tau1']) for a in g)))
        print('   degrees:', sorted(set(len(a['P']) - 1 for a in uns)), '  number of values of c:', len(set(a['c'] for a in uns)))
        g2 = [a for a in uns if 'a' in a]
        print('   weight a: min %.4f max %.4f ; a - Fejer lower bound: min %.4f ; a/kappa0: min %.4f' % (
            min(a['a'] for a in g2), max(a['a'] for a in g2), min(a['a'] - a['fejer_lower_bound_for_a'] for a in g2), min(a['a'] / a['kappa0'] for a in g2)))
        print('   a l1^2 / L^3: min %.4f max %.4f ;  L / l1^(2/3): min %.4f max %.4f' % (
            min(a['ratio'] for a in g2), max(a['ratio'] for a in g2), min(a['expo'] for a in g2), max(a['expo'] for a in g2)))
        g2.sort(key=lambda a: -a['ratio'])
        print('   largest a l1^2/L^3:', [(round(a['ratio'], 4), round(a['tau1'], 5), round(a['tau2'], 5), round(a['a'], 3), a['c']) for a in g2[:6]])
    if und:
        print('undecided examples:', [(a['P'], a['tau1'], a['tau2']) for a in und[:5]])


if __name__ == '__main__':
    main()
