"""All the roots whose mirror meets the axis of V = s_0 U, for a pair (P, 2) of mass < 1/2 (so that V is
hyperbolic with spectral radius tau_1, the number produced by (P, 1)).  22 December 2026.
Module used by exponent_one_checks.py and exponent_one_raising.py (build_V, pair_from_sequence).

Basis alpha_n = V^n v_0 (0 <= n < r) of the lattice of (P, 2): Gram matrix psi(|i - j|), V = companion matrix of
its characteristic polynomial (S_1 if eps = -1, (z - 1) S_1 if eps = +1).  The fixed vector f of V has
<f, alpha_n> = -1, so a vector sum c_i alpha_i is orthogonal to f exactly when sum c_i = 0.

For every root whose mirror meets the axis of V in one period (views_lib.crossing_roots, complete enumeration):
  - is it orthogonal to f ?
  - if yes, the series F' = 1/2 + sum r'_k x^k with r'_0 = 1, r'_1 = 0, r'_(k+1) - 2 r'_k + r'_(k-1) = -<rho, V^k rho>
    is tested: rational function, pair (P', m') recovered, P' Pisot, m' >= 2, same number tau_1.

Usage: python hidden_roots_axis.py            (the 22 known pairs of mass < 1/2 with tau_2 <= 33/25)
"""
import json
import os
import sys
from decimal import Decimal as Dc
from fractions import Fraction as Fr

import numpy as np
from flint import fmpz_mat, fmpz_poly

import reduction as R
import views_lib as VL
from two_exponents import load_pairs, mass, polys, sdiv, pisot_root

HERE = os.path.dirname(os.path.abspath(__file__))


def build_V(c):
    """dict in the format of views_lib.build, for the isometry V in the basis alpha_n"""
    eps, S1, S2 = polys(c)
    chi = list(S1) if eps == -1 else R.pmul([-1, 1], S1)
    if chi[-1] < 0:
        chi = [-x for x in chi]
    r = len(chi) - 1
    assert chi[r] == 1
    den = R.pmul([1, -1], S1)
    s = sdiv(S2, den, 3 * r + 40)
    psi = [2] + [int(x) for x in s[1:]]
    G = np.array([[psi[abs(i - j)] for j in range(r)] for i in range(r)], dtype=object)
    V = np.zeros((r, r), dtype=object)
    for i in range(r):
        for j in range(r):
            V[i, j] = 0
    for i in range(r - 1):
        V[i + 1, i] = 1
    for i in range(r):
        V[i, r - 1] = -chi[i]
    iso = bool((V.T.dot(G).dot(V) == G).all())
    det = int(fmpz_mat(r, r, [int(G[i, j]) for i in range(r) for j in range(r)]).det())
    L = dict(P=c, r=r, S=chi, phi=psi, G=G, U=V, isometry=iso, det=det)
    rts = np.roots(chi[::-1])
    real = [z.real for z in rts if abs(z.imag) < 1e-9 and z.real > 1 + 1e-9]
    tau = VL.dec_root(chi, max(real))

    def eigvec(lam):
        q = [Dc(0)] * r
        q[r - 1] = Dc(1)
        for i in range(r - 1, 0, -1):
            q[i - 1] = Dc(chi[i]) + lam * q[i]
        return q
    up = eigvec(tau); um = eigvec(1 / tau)
    Gd = [[Dc(int(G[i, j])) for j in range(r)] for i in range(r)]

    def ip(a, b):
        return sum(a[i] * sum(Gd[i][j] * b[j] for j in range(r)) for i in range(r))
    if ip(up, um) > 0:
        um = [-x for x in um]
    kappa = -ip(up, um)
    sc = (Dc(1) / (2 * kappa)).sqrt()
    up = [x * sc for x in up]
    L.update(tau=tau, logtau=float(tau.ln()), up=up, um=um, Gd=Gd, psi=psi,
             null_err=float(max(abs(ip(up, up)), abs(ip(um, um)))))
    return L


def berlekamp_massey(seq):
    """minimal connection polynomial C (C[0] = 1) over Q with sum_j C[j] s[n - j] = 0"""
    C = [Fr(1)]; Bp = [Fr(1)]; Lr = 0; m = 1; b = Fr(1)
    for n in range(len(seq)):
        d = Fr(seq[n])
        for i in range(1, Lr + 1):
            if i < len(C):
                d += C[i] * seq[n - i]
        if d == 0:
            m += 1
        elif 2 * Lr <= n:
            T = C[:]
            coef = d / b
            C = C + [Fr(0)] * (len(Bp) + m - len(C))
            for i, x in enumerate(Bp):
                C[i + m] -= coef * x
            Lr = n + 1 - Lr; Bp = T; b = d; m = 1
        else:
            coef = d / b
            C = C + [Fr(0)] * (len(Bp) + m - len(C))
            for i, x in enumerate(Bp):
                C[i + m] -= coef * x
            m += 1
    return C[:Lr + 1]


def pair_from_sequence(phi, K):
    """phi(0..K) -> (ok, m', P', info): the pair whose function is 1/2 + sum r_k x^k"""
    r = [1, 0]
    for k in range(1, K):
        r.append(2 * r[k] - r[k - 1] - phi[k])
    ser = [Fr(0)] + [Fr(x) for x in r[1:K]]                 # F - 1/2
    C = berlekamp_massey(ser)
    d = len(C) - 1
    if 2 * d + 4 > K:
        return False, None, None, 'series not rational of small degree (%d)' % d
    num = [sum(C[j] * ser[n - j] for j in range(0, min(n, d) + 1)) for n in range(d + 1)]
    if any(x.denominator != 1 for x in C) or any(x.denominator != 1 for x in num):
        return False, None, None, 'non-integral rational function'
    D = [int(x) for x in C]; Nn = [int(x) for x in num]
    while len(Nn) > 1 and Nn[-1] == 0:
        Nn.pop()
    # F - 1/2 = N/D = -x^m P'/S',  S' = eps' D,  x^m P' = -eps' N
    m = next(i for i, x in enumerate(Nn) if x != 0)
    lead = Nn[-1]
    if abs(lead) != 1:
        return False, m, None, 'numerator not monic'
    epsp = -lead
    Pp = [-epsp * x for x in Nn[m:]]
    k = len(Pp) - 1
    S = [0] * (k + m + 1)
    for i, x in enumerate(Pp):
        S[i + m] += x
    e2 = 1 if Pp[0] > 0 else -1
    for i, x in enumerate(reversed(Pp)):
        S[i] += e2 * x
    Dfull = [epsp * x for x in D] + [0] * (len(S) - len(D))
    consistent = (e2 == epsp) and (S == Dfull[:len(S)])
    pis = pisot_root(Pp) is not None
    return (consistent and pis and m >= 1), m, Pp, 'consistent S\' = eps\' D: %s; P\' Pisot: %s' % (consistent, pis)


def analyse(c, verbose=True):
    L = build_V(c)
    r = L['r']; psi = L['psi']
    assert L['isometry'] and L['det'] != 0 and L['null_err'] < 1e-40
    cross, inside = VL.crossing_roots(L, 0.0)
    eps, S1, S2 = polys(c)
    tau1 = float(L['tau'])
    res = dict(deg=len(c) - 1, r=r, tau1=tau1, n_cross=len(cross), n_inside=len(inside), in_f_perp=0, pairs=[])
    K = 6 * r + 60
    seen = set()
    for t, x in cross:
        if sum(x) != 0:
            continue
        res['in_f_perp'] += 1
        cv = {i: xi for i, xi in enumerate(x) if xi}
        phi = [sum(ci * cj * psi[abs(k + j - i)] for i, ci in cv.items() for j, cj in cv.items()) for k in range(K + 1)] \
            if K + r < len(psi) else None
        if phi is None:
            den = R.pmul([1, -1], S1)
            s = sdiv(S2, den, K + r + 5)
            psi2 = [2] + [int(v) for v in s[1:]]
            phi = [sum(ci * cj * psi2[abs(k + j - i)] for i, ci in cv.items() for j, cj in cv.items()) for k in range(K + 1)]
        ok, m, Pp, info = pair_from_sequence(phi, K)
        key = (m, tuple(Pp) if Pp else None)
        if ok:
            t1 = R.largest_real_root(R.padd([0] * m + Pp, [(1 if Pp[0] > 0 else -1) * v for v in Pp[::-1]]))
            same = abs(t1 - tau1) < 1e-8
        else:
            same = False
        res['pairs'].append(dict(root=sorted(cv.items()), ok=bool(ok), m=m, degP=(len(Pp) - 1 if Pp else None), same_tau=bool(same), info=info))
        if verbose and key not in seen:
            seen.add(key)
            print('      root %s -> pair (P\', m\'): m\' = %s, deg P\' = %s, %s, same number: %s'
                  % (sorted(cv.items())[:8], m, (len(Pp) - 1 if Pp else None), info, same))
    return res


def main():
    pairs = [c for c, th in load_pairs()]
    for name in ('engineC_m2_13over10_131over100.json', 'engineC_m2_131over100_33over25.json'):
        pairs += [list(P) for P in json.load(open(os.path.join(HERE, 'out', name)))['inside']]
    for c in pairs:
        kind, cm = mass(c)
        if cm is None or cm >= Fr(1, 2):
            continue
        f = R.coeffs_f1(c, 400)
        zero = [n for n in range(2, 401) if f[n] == 0]
        print('deg P %2d, mass %s, first vanishing coefficient: %s' % (len(c) - 1, cm, zero[:1] or 'none'))
        res = analyse(c)
        good = [p for p in res['pairs'] if p['ok'] and p['same_tau'] and p['m'] >= 2]
        print('   rank %d, tau_1 = %.6f: roots whose mirror meets the axis of V in one period: %d (mirror containing the axis: %d); '
              'orthogonal to f: %d; of these, giving a pair of level 1 with the same number: %d'
              % (res['r'], res['tau1'], res['n_cross'], res['n_inside'], res['in_f_perp'], len(good)), flush=True)


if __name__ == '__main__':
    main()
