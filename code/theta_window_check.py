"""Check of the "window" statements for the exponent 1 (22 December 2026, evening; see
ADDENDUM_2026-12-22_evening.md).

Setting: P a Pisot polynomial (ascending integer list), theta its root outside the unit circle, eps = sign P(0),
S(x) = P*(x) + eps x P(x) (the polynomial z P + eps P* read in x = 1/z), w = 1 + |P(0)|.  When (P, 1) produces a
Salem number tau:
     G(x) := eps x P(x)/S(x) = sum_{n >= 1} |r_n| x^n ,     F = 1/2 - G,   r_n = -|r_n| <= 0,  r_1 = 1 - w.
Statements checked here on the pairs of the scan `out/typeC_scan.json` (5491 Pisot polynomials for which (P, 1)
produces a Salem number), with exact integer power series (KMAX terms):
  (a) all the coefficients of G are >= 0, and the first one is w - 1;
  (b) G(1/theta) = 1 (the pole of eps x P/P* = G/(1 - G));
  (c) if no r_n vanishes for n >= 2 ("necklace"), then theta >= theta_w := (w + sqrt(w^2 - 4w + 8))/2
      (theta_2 = 2, theta_3 = (3 + sqrt 5)/2, ...);
  (d) if theta < theta_w, then r_n = 0 for some n with 2 <= n <= N0(theta, w), where N0 is the largest n with
      (w - 1)/theta + sum_{2 <= k < n} theta^-k <= 1;
  (e) |r_n| <= w U_n - 1 with U_n = (cosh(n l) - 1)/(cosh(l) - 1), l = log tau;
  (f) renewal form: the coefficients u_k of eps P(x)/P*(x) are positive integers and satisfy
      u_k = sum_{j=1..k+1} |r_j| u_(k-j)  (u_(-1) := 1).
Usage:  python theta_window_check.py
"""
import io
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
KMAX = 300
FAILS = []


def expect(label, got, want):
    ok = (got == want)
    print('   EXPECT %-84s %s  (computed %s)' % (label, 'ok' if ok else 'FAILED, expected %s' % (want,), got))
    if not ok:
        FAILS.append(label)


def series_div(num, den, K):
    """coefficients 0..K of num/den (integer lists, den[0] = +-1)"""
    assert abs(den[0]) == 1
    out = []
    for k in range(K + 1):
        c = (num[k] if k < len(num) else 0) - sum(den[j] * out[k - j] for j in range(1, min(k, len(den) - 1) + 1))
        out.append(c * den[0])
    return out


def main():
    data = json.load(io.open(os.path.join(HERE, 'out', 'typeC_scan.json'), encoding='utf-8'))
    n = len(data)
    cnt = dict(a=0, b=0, c_neck=0, c_ok=0, d_below=0, d_ok=0, e=0, f=0)
    worst_b = 0.0
    min_theta_neck = {}
    max_first_zero = 0
    by_level = {}
    slack_e = 10.0
    for e in data:
        P = [int(x) for x in e['P']]
        d = len(P) - 1
        eps = 1 if P[0] > 0 else -1
        assert eps == e['eps']
        w = 1 + abs(P[0])
        Pstar = P[::-1]
        S = [(Pstar[i] if i <= d else 0) + (eps * P[i - 1] if i >= 1 else 0) for i in range(d + 2)]
        G = series_div([0] + [eps * x for x in P], S, KMAX)
        theta = e['theta']
        tau = e['tau1']
        # (a)
        if G[0] == 0 and G[1] == w - 1 and all(x >= 0 for x in G):
            cnt['a'] += 1
        # (b) with the tail estimated: sum to K terms, the tail decays like (tau/theta)^K
        lt = math.log(theta)
        val = sum(math.exp(math.log(G[k]) - k * lt) for k in range(1, KMAX + 1) if G[k] > 0)
        tail = (tau / theta) ** KMAX
        worst_b = max(worst_b, abs(val - 1) if tail < 1e-9 else 0.0)
        if tail >= 1e-9 or abs(val - 1) < 1e-6:
            cnt['b'] += 1
        # (c), (d)
        th_w = (w + math.sqrt(w * w - 4 * w + 8)) / 2
        first_zero = next((k for k in range(2, KMAX + 1) if G[k] == 0), None)
        by_level.setdefault(w, [0, 0])
        if first_zero is None:
            cnt['c_neck'] += 1
            by_level[w][0] += 1
            min_theta_neck[w] = min(min_theta_neck.get(w, 1e9), theta)
            if theta >= th_w - 1e-9:
                cnt['c_ok'] += 1
        else:
            by_level[w][1] += 1
        if theta < th_w - 1e-9:
            cnt['d_below'] += 1
            # N0: largest n with (w-1)/theta + sum_{2<=k<n} theta^-k <= 1
            acc = (w - 1) / theta
            N0 = 2
            while acc + theta ** (-N0) <= 1 + 1e-12 and N0 < 10 ** 5:
                acc += theta ** (-N0)
                N0 += 1
            if first_zero is not None and first_zero <= N0:
                cnt['d_ok'] += 1
            if first_zero is not None:
                max_first_zero = max(max_first_zero, first_zero)
        # (e)
        l = math.log(tau)
        ok = True
        for k in range(1, 61):
            U = (math.cosh(k * l) - 1) / (math.cosh(l) - 1)
            b = w * U - 1
            if G[k] > b * (1 + 1e-9) + 1e-6:
                ok = False
            if G[k] > 0:
                slack_e = min(slack_e, b / G[k])
        cnt['e'] += ok
        # (f)
        u = series_div([eps * x for x in P], Pstar, 80)
        ok = all(x > 0 for x in u)
        for k in range(0, 80):
            rhs = sum(G[j] * (u[k - j] if k - j >= 0 else 1) for j in range(1, k + 2))
            if u[k] != rhs:
                ok = False
        cnt['f'] += ok
    # (h) closed form of the upper bound: theta^2 - (y + w) theta - (w - 1) <= 0, y = tau + 1/tau
    cnt_h = 0
    closest = 10.0
    for e in data:
        w = 1 + abs(int(e['P'][0]))
        th = e['theta']
        y = e['tau1'] + 1 / e['tau1']
        val = th * th - (y + w) * th - (w - 1)
        if val <= 1e-6 * th * th:
            cnt_h += 1
        closest = min(closest, (w + y) - (th - (w - 1) / th))
    # (g) an example for Lehmer's number: P = z^10 - z^9 - 2z^8 - z^7 + z^6 + z^5 + z^4 + z^3 - z - 1
    Pex = [-1, -1, 0, 1, 1, 1, 1, -1, -2, -1, 1]
    L = [1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1]
    zP = [0] + Pex
    S1 = [zP[i] - (Pex[::-1][i] if i <= 10 else 0) for i in range(12)]          # z P - P*, eps = -1
    zm1L = [(L[i - 1] if i >= 1 else 0) - (L[i] if i <= 10 else 0) for i in range(12)]
    Sx = [(Pex[::-1][i] if i <= 10 else 0) - (Pex[i - 1] if i >= 1 else 0) for i in range(12)]
    Gex = series_div([0] + [-x for x in Pex], Sx, 400)
    import numpy as np
    rts = np.roots(Pex[::-1])
    outside = [z for z in rts if abs(z) > 1]
    print('pairs of the scan:', n)
    expect('(g) example: z P - P* = (z - 1) L(z) for P = z^10 - z^9 - 2z^8 - z^7 + z^6 + z^5 + z^4 + z^3 - z - 1', S1, zm1L)
    expect('(g) example: |f_n| = 1 for n <= 7, |f_8| = 3, all |f_n| >= 1 for n <= 400', (Gex[1:9], all(x >= 1 for x in Gex[1:])), ([1, 1, 1, 1, 1, 1, 1, 3], True))
    expect('(g) example: one root outside the unit circle, real, between 2.016 and 2.0161; the others inside',
           (len(outside), 2.016 < outside[0].real < 2.0161, abs(outside[0].imag) < 1e-12, all(abs(z) < 1 - 1e-6 for z in rts if abs(z) <= 1)), (1, True, True, True))
    expect('(h) theta^2 - (tau + 1/tau + w) theta - (w - 1) <= 0: all pairs', cnt_h, n)
    print('       smallest value of (w + tau + 1/tau) - (theta - (w - 1)/theta): %.3e' % closest)
    expect('(a) coefficients of G nonnegative, first one w - 1: all pairs', cnt['a'], n)
    expect('(b) G(1/theta) = 1 (to 1e-6, when the tail is negligible): all pairs', cnt['b'], n)
    print('       largest |G(1/theta) - 1| = %.2e' % worst_b)
    expect('(c) necklaces have theta >= theta_w: all of them', cnt['c_ok'], cnt['c_neck'])
    print('       necklaces: %d of %d pairs; by level w: (necklaces, others) %s' % (cnt['c_neck'], n, {k: tuple(v) for k, v in sorted(by_level.items())[:8]}))
    print('       smallest theta of a necklace, by level: %s' % {k: round(v, 6) for k, v in sorted(min_theta_neck.items())[:8]})
    expect('(d) theta < theta_w: a zero r_n at some n <= N0(theta, w): all such pairs', cnt['d_ok'], cnt['d_below'])
    print('       pairs with theta < theta_w: %d; largest index of the first zero among them: %d' % (cnt['d_below'], max_first_zero))
    expect('(e) |r_n| <= w U_n - 1 for n <= 60: all pairs', cnt['e'], n)
    print('       smallest ratio (w U_n - 1)/|r_n| seen: %.6f' % slack_e)
    expect('(f) renewal relation between the coefficients of eps P/P* and the |r_n|: all pairs', cnt['f'], n)
    print('ALL CHECKS PASSED' if not FAILS else 'FAILED: %s' % FAILS)
    sys.exit(0 if not FAILS else 1)


if __name__ == '__main__':
    main()
