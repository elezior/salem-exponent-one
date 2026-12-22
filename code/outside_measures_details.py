"""Details of the measures which violate the inequality (22 December 2026).

For the measures without supplement of the 47 known Salem numbers below 1.3 with c' < 0: the polynomial P' and
the exponent m' with  F = 1/2 - x^m' P'/(x^m' P' + eps' P'^*),  and the roots of P' outside the unit circle
(Proposition 20 of the note: exactly two, real, one on each side of tau).

For the three numbers which no exponent >= 2 produces and which carry a measure (degrees 26 and 36 without
supplement, degree 34 with the supplement Phi_6): P', c', A, the factorisation of z^2 P' - P'^*, and the number
given by the exponent 1 of P' (the root of z P' - P'^* outside the unit circle), which is each time one of the 41
numbers produced with an exponent >= 2.
"""
import collections
import json
import os
import sys
from fractions import Fraction as Fr

import numpy as np
from flint import fmpz_poly

import moment_measures as MM
from exponent_one_checks import S_of, outside_roots

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    known = json.load(open(os.path.join(HERE, 'out', 'known47.json')))
    level1 = {tuple(k['M']): k['value'] for k in known if k['level1']}
    shapes = collections.Counter()
    found = []
    for k in known:
        M = k['M']
        runs = [()] if k['level1'] or k['deg'] != 34 else [(), (6,)]
        for I in runs:
            out, nodes, width = MM.measures(M, I)
            for o in out:
                if o['pair']:
                    continue
                Pp = o['Pp']; m = o['m']
                outr = outside_roots(Pp)
                real = all(abs(z.imag) < 1e-9 for z in outr)
                tau = float(k['value'])
                shape = (len(outr), real, bool(len(outr) == 2 and real and outr[0].real < tau < outr[1].real))
                if not I:
                    shapes[shape] += 1
                if k['level1']:
                    continue
                S = fmpz_poly(S_of(Pp, m))
                q, r = divmod(S, fmpz_poly(M))
                S1 = S_of(Pp, 1)
                o1 = outside_roots(S1)
                ident = None
                for p, e in fmpz_poly(S1).factor()[1]:
                    c = tuple(int(x) for x in p.coeffs())
                    if c in level1:
                        ident = level1[c]
                print('degree %d, tau = %s (not produced with an exponent >= 2), supplement %s' % (k['deg'], k['value'][:16], list(o['supplement'])))
                print('   m\' = %d, P\' (ascending) = %s' % (m, Pp))
                print('   degree of P\' = %d, P\'(0) = %d; roots of P\' outside the unit circle: %s (shape %s)'
                      % (len(Pp) - 1, Pp[0], [round(z.real, 9) for z in outr], shape))
                print('   z^2 P\' - P\'^* = M * %s, remainder zero: %s' % ([([int(x) for x in p.coeffs()], e) for p, e in q.factor()[1]], r == 0))
                print('   c\' = %s, 1 - 2c\' = %s, A = %.9f' % (o['c'], 1 - 2 * o['c'], o['A']))
                print('   exponent 1: roots of z P\' - P\'^* outside the unit circle: %s; it is the known number %s, produced with an exponent >= 2'
                      % ([round(z.real, 9) for z in o1], ident))
                found.append((k['deg'], list(o['supplement']), str(o['c']), len(o1), ident[:12] if ident else None, shape))
    print('shapes (number of roots of P\' outside, all real, one on each side of tau) for the measures without supplement with c\' < 0:', dict(shapes))
    want = [(26, [], '-15/26', 1, '1.2163916611', (2, True, True)), (34, [6], '-3/2', 1, '1.2672964425', (2, True, True)),
            (36, [], '-3/2', 1, '1.2000265239', (2, True, True))]
    ok = (dict(shapes) == {(2, True, True): 36} and sorted(found) == sorted(want))
    if not ok:
        print('found:', sorted(found))
    print('ALL CHECKS PASSED' if ok else 'FAILED')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
