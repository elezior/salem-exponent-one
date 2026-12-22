"""The three known Salem numbers below 1.3 which no exponent >= 2 produces and which carry a measure
(Example 22 of the note on the exponent one, version 2): a direct check on the lattices.

For each of them, from the polynomial P' (two real roots outside the unit circle) and m' = 2:
   phi(k) from F = 1/2 - x^2 P'/(x^2 P' - P'^*)  (r_0 = 1, r_1 = 0, phi(k) = -(r_(k+1) - 2 r_k + r_(k-1))),
   the lattice Z[z]/(S0), S0 = (z^2 P' - P'^*)/(z - 1), with the Gram matrix phi(i - j) in the basis 1, z, ...:
   - S0 = M (or M Phi_6), the minimal polynomial of the number (times Phi_6);
   - the Gram matrix is even, non-degenerate, with exactly one negative eigenvalue (exact: signs of the leading
     minors of a congruent matrix are not used; the inertia is computed with rational LDL^t);
   - multiplication by z is an isometry;
   - v_0 = 1 is a root, the axis crosses its mirror (A > 0), there is no fixed vector, and
     <f, f> = 1 - 2c' for f = (z - 1)^(-1) v_0, which is larger than 1.
"""
import json
import os
import sys
from fractions import Fraction as Fr

import numpy as np
from flint import fmpq, fmpq_mat, fmpz_mat, fmpz_poly

from two_exponents import sdiv
from exponent_one_checks import S_of

HERE = os.path.dirname(os.path.abspath(__file__))

CASES = [(26, [-1, -1, -1, -1, -1, -1, 0, 1, 2, 3, 4, 4, 4, 4, 3, 2, 1, 0, -1, -2, -1, -1, -1, -1, -1, 1], Fr(-15, 26), False),
         (36, [-1, -2, -2, -1, 0, 1, 2, 3, 3, 2, 1, 1, 2, 2, 1, 0, -1, -1, -1, 0, 2, 3, 2, 1, 1, 2, 3, 3, 2, 1, -1, -3, -3, -2, 0, 1], Fr(-3, 2), False),
         (34, [-1, 1, -1, 1, 0, 0, 1, -1, 2, -1, 1, 0, 0, 0, 0, 0, -1, 1, -2, 2, -2, 2, -1, 0, 2, -3, 5, -4, 3, -1, 0, 2, -3, 3, -3, 1], Fr(-3, 2), True)]


def inertia(G):
    """(positive, negative, zero) for a symmetric integer matrix, by exact LDL^t with symmetric pivoting"""
    n = len(G)
    A = [[Fr(x) for x in row] for row in G]
    pos = neg = zero = 0
    idx = list(range(n))
    while idx:
        p = next((i for i in idx if A[i][i] != 0), None)
        if p is None:
            # a 2x2 hyperbolic block if some off-diagonal entry is non-zero
            pair = next(((i, j) for i in idx for j in idx if i < j and A[i][j] != 0), None)
            if pair is None:
                zero += len(idx)
                break
            i, j = pair
            for k in idx:
                A[i][k] += A[j][k]
            for k in idx:
                A[k][i] += A[k][j]
            p = i
        d = A[p][p]
        pos += d > 0; neg += d < 0
        rest = [i for i in idx if i != p]
        for i in rest:
            f = A[i][p] / d
            if f:
                for k in rest:
                    A[i][k] -= f * A[p][k]
        idx = rest
    return pos, neg, zero


def main():
    six = {k['deg']: k for k in json.load(open(os.path.join(HERE, 'out', 'six_outside.json')))}
    ok_all = True
    for deg, Pp, cprime, phi6 in CASES:
        M = fmpz_poly(six[deg]['M'])
        S = fmpz_poly(S_of(Pp, 2))
        S0, rem = divmod(S, fmpz_poly([-1, 1]))
        assert rem == 0
        want = M * (fmpz_poly([1, -1, 1]) if phi6 else fmpz_poly([1]))
        r = S0.degree()
        K = 3 * r + 10
        g = sdiv([0, 0] + list(Pp), [int(x) for x in S.coeffs()], K + 3)
        rr = [1] + [-int(g[j]) for j in range(1, K + 3)]
        phi = [2] + [-(rr[k + 1] - 2 * rr[k] + rr[k - 1]) for k in range(1, K + 1)]
        G = [[phi[abs(i - j)] for j in range(r)] for i in range(r)]
        even = all(G[i][i] % 2 == 0 for i in range(r))
        det = int(fmpz_mat(r, r, [G[i][j] for i in range(r) for j in range(r)]).det())
        pos, neg, zero = inertia(G)
        # multiplication by z: companion matrix of S0
        c = [int(x) for x in S0.coeffs()]
        U = [[0] * r for _ in range(r)]
        for i in range(r - 1):
            U[i + 1][i] = 1
        for i in range(r):
            U[i][r - 1] = -c[i]
        Um = np.array(U, dtype=object); Gm = np.array(G, dtype=object)
        iso = bool((Um.T.dot(Gm).dot(Um) == Gm).all())
        # f = (U - 1)^(-1) v_0
        A = fmpq_mat(r, r, [fmpq(U[i][j] - (1 if i == j else 0)) for i in range(r) for j in range(r)])
        b = fmpq_mat(r, 1, [fmpq(1)] + [fmpq(0)] * (r - 1))
        f = A.solve(b)
        fl = [Fr(int(f[i, 0].p), int(f[i, 0].q)) for i in range(r)]
        nf = sum(fl[i] * G[i][j] * fl[j] for i in range(r) for j in range(r))
        # A = sin^2 of the angle: phi(k) ~ A tau^k
        tau = float(six[deg]['value'])
        Aval = phi[K] / (tau ** K + tau ** (-K))
        good = (S0 == want and even and det != 0 and (pos, neg, zero) == (r - 1, 1, 0) and iso and G[0][0] == 2
                and nf == 1 - 2 * cprime and nf > 1 and Aval > 0 and int(S0(1)) != 0)
        ok_all = ok_all and good
        print('degree %d: rank %d, S0 = M%s: %s, even: %s, determinant %d, signature (%d, %d), z is an isometry: %s, <v0,v0> = %d, S0(1) = %d, '
              '<f,f> = %s = 1 - 2c\': %s, A = %.6f  -> %s'
              % (deg, r, ' Phi_6' if phi6 else '', S0 == want, even, det, pos, neg, iso, G[0][0], int(S0(1)), nf, nf == 1 - 2 * cprime, Aval, 'ok' if good else 'FAILED'))
    print('ALL CHECKS PASSED' if ok_all else 'FAILED')
    sys.exit(0 if ok_all else 1)


if __name__ == '__main__':
    main()
