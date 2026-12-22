"""Direct test of the statement on the Pisot numbers below 2 (22 December 2026, evening; see
ADDENDUM_2026-12-22_evening.md, Corollary C).

Brute force: all monic integer polynomials P with constant term +-1,
     degree 2..9 with coefficients in [-2, 2],   degree 10..12 with coefficients in [-1, 1],
which have exactly one root theta outside the unit circle, real, 1 < theta < 2, and all the other roots inside
(distance to the circle > 1e-6).  For each of them, with eps = sign P(0):
  (1) z P + eps P*, divided exactly by its cyclotomic factors (python-flint factorisation; a multiple root on the
      circle is not located by floating point), is 1 or has exactly one root outside the unit circle; if it has
      one, tau_1, then
        - tau_1 < theta,
        - the exact power series G = x P/(x P + eps P*) = sum |f_n| x^n has nonnegative coefficients, |f_1| = 1,
          and |f_n| = 0 for some n with 2 <= n <= N0(theta) (N0 = the least N with 1/theta + sum_{k=2..N} theta^-k > 1);
        - tau_1 >= Lehmer's number (to 1e-9);
  (2) z P - eps P* has a real root larger than theta.
Usage:  python pisot_below_two_check.py
"""
import itertools
import math
import sys
import time

import numpy as np
from flint import fmpz_poly

LEHMER = 1.1762808182599175
FAILS = []
CYCLO = {tuple(int(x) for x in fmpz_poly.cyclotomic(k).coeffs()) for k in range(1, 800)}


def expect(label, got, want):
    ok = (got == want)
    print('   EXPECT %-84s %s  (computed %s)' % (label, 'ok' if ok else 'FAILED, expected %s' % (want,), got))
    if not ok:
        FAILS.append(label)


def series_div(num, den, K):
    out = []
    for k in range(K + 1):
        c = (num[k] if k < len(num) else 0) - sum(den[j] * out[k - j] for j in range(1, min(k, len(den) - 1) + 1))
        out.append(c * den[0])
    return out


def batches(d, H, size=200000):
    """arrays of ascending coefficient vectors (p_0 = +-1, p_d = 1), middle coefficients in [-H, H]"""
    rng = range(-H, H + 1)
    buf = []
    for mid in itertools.product(rng, repeat=d - 1):
        for c0 in (-1, 1):
            buf.append((c0,) + mid + (1,))
        if len(buf) >= size:
            yield np.array(buf, dtype=np.int64)
            buf = []
    if buf:
        yield np.array(buf, dtype=np.int64)


def roots_batch(A):
    """roots of the monic polynomials (rows of A, ascending) as eigenvalues of companion matrices"""
    K, n1 = A.shape
    d = n1 - 1
    C = np.zeros((K, d, d))
    C[:, np.arange(1, d), np.arange(0, d - 1)] = 1.0
    C[:, :, d - 1] = -A[:, :d]
    return np.linalg.eigvals(C)


def main():
    t0 = time.time()
    tot = dict(pisot=0, flat=0, produce=0, tau_lt_theta=0, nonneg=0, zero=0, ge_lehmer=0, eq_lehmer=0, other_sign=0, one_out=0)
    max_zero = 0
    min_tau = 10.0
    by_deg = {}
    for d in range(2, 13):
        H = 2 if d <= 9 else 1
        found = 0
        for A in batches(d, H):
            R = roots_batch(A)
            mod = np.abs(R)
            out = mod > 1 + 1e-6
            inside = mod < 1 - 1e-6
            sel = (out.sum(axis=1) == 1) & (inside.sum(axis=1) == d - 1)
            for idx in np.nonzero(sel)[0]:
                r = R[idx][out[idx]][0]
                if abs(r.imag) > 1e-9 or not (1 < r.real < 2):
                    continue
                theta = float(r.real)
                P = [int(x) for x in A[idx]]
                eps = 1 if P[0] > 0 else -1
                found += 1
                tot['pisot'] += 1
                Pst = P[::-1]
                S = [(P[i - 1] if i >= 1 else 0) + eps * (Pst[i] if i <= d else 0) for i in range(d + 2)]
                T = [(P[i - 1] if i >= 1 else 0) - eps * (Pst[i] if i <= d else 0) for i in range(d + 2)]
                # exact: remove the cyclotomic factors of S (they can be multiple, and a multiple root on the
                # circle is not located by floating point), then look at the roots of what is left
                rest = fmpz_poly([1])
                for q, mult in fmpz_poly(S).factor()[1]:
                    if tuple(int(x) for x in q.coeffs()) not in CYCLO and tuple(-int(x) for x in q.coeffs()) not in CYCLO:
                        rest = rest * q ** mult
                if rest.degree() == 0:
                    outs = []
                else:
                    rs = np.roots([int(x) for x in rest.coeffs()][::-1])
                    outs = [z for z in rs if abs(z) > 1 + 1e-9]
                if len(outs) <= 1 and (rest.degree() == 0 or len(outs) == 1):
                    tot['one_out'] += 1
                rt = np.roots(T[::-1])
                if any(abs(z.imag) < 1e-9 and z.real > theta + 1e-9 for z in rt):
                    tot['other_sign'] += 1
                if not outs:
                    tot['flat'] += 1
                    continue
                tot['produce'] += 1
                tau = float(max(z.real for z in outs))
                min_tau = min(min_tau, tau)
                if tau < theta - 1e-9:
                    tot['tau_lt_theta'] += 1
                # exact series G = x P(x) / (x P(x) + eps P*(x)); the denominator has constant term eps
                G = series_div([0] + P, S, 60)
                if all(x >= 0 for x in G) and G[1] == 1:
                    tot['nonneg'] += 1
                acc = 1 / theta
                N0 = 1
                while acc <= 1 + 1e-12:
                    N0 += 1
                    acc += theta ** (-N0)
                z0 = next((k for k in range(2, 61) if G[k] == 0), None)
                if z0 is not None and z0 <= N0:
                    tot['zero'] += 1
                    max_zero = max(max_zero, z0)
                if tau >= LEHMER - 1e-9:
                    tot['ge_lehmer'] += 1
                if abs(tau - LEHMER) < 1e-9:
                    tot['eq_lehmer'] += 1
        by_deg[d] = found
        print('   degree %2d (coefficients in [-%d, %d]): %d Pisot polynomials with theta < 2   (%.0f s)' % (d, H, H, found, time.time() - t0), flush=True)
    n, m = tot['pisot'], tot['produce']
    print('Pisot polynomials with theta < 2 in the sample: %d; z P + eps P* has a root outside the circle for %d of them, none for %d' % (n, m, tot['flat']))
    expect('z P + eps P* without its cyclotomic factors: 1, or exactly one root outside the unit circle: all', tot['one_out'], n)
    expect('(1) tau_1 < theta: all the producing ones', tot['tau_lt_theta'], m)
    expect('(1) coefficients |f_n| nonnegative with |f_1| = 1 (n <= 60): all the producing ones', tot['nonneg'], m)
    expect('(1) some f_n = 0 with 2 <= n <= N0(theta): all the producing ones', tot['zero'], m)
    expect('(1) tau_1 >= Lehmer\'s number: all the producing ones', tot['ge_lehmer'], m)
    expect('(2) z P - eps P* has a real root larger than theta: all', tot['other_sign'], n)
    print('       smallest tau_1: %.10f (equal to Lehmer\'s number for %d polynomials); largest index of the first zero: %d' % (min_tau, tot['eq_lehmer'], max_zero))
    print('ALL CHECKS PASSED' if not FAILS else 'FAILED: %s' % FAILS)
    sys.exit(0 if not FAILS else 1)


if __name__ == '__main__':
    main()
