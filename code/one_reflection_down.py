"""One reflection down (addendum of 22 December 2026 to version 2 of the note on the exponent one).

Lemma.  Let g be an isometry of a lattice of signature (n, 1) with spectral radius tau > 1 and rho a vector of
positive norm whose mirror is crossed by the axis of g.  Then the spectral radius of s_rho g is smaller than tau.
(Triangle inequality in hyperbolic space; see ADDENDUM_2026-12-22.md.)

This program compares the lemma with data; it proves nothing.

Part A.  For a pair (P, m), m >= 2, the lemma gives tau_(m-1) < tau_m, where tau_j is the root outside the unit
circle of z^j P + eps P^* (when there is one).  Checked in double precision for the pairs of the lists (576
pairs with m = 2 and 39 pairs with m >= 3, numbers up to 13/10) and for the 5491 pairs (P, 2) of mass < 1/2 of
the family of the note (degree 2 to 12).

Part B.  For the measures which violate the inequality (c' < 0, no atom at 2) of the 47 known Salem numbers
below 1.3, with the supplements Phi_j, j in J: the exponent m', the roots outside the unit circle of
z^(m'-1) P' + eps' P'^* (the polynomial of s_rho g), and whether the number sigma which it gives is one of the
numbers produced with an exponent >= 2.

    python one_reflection_down.py [j,j,...] [processes]      default 2,3,4,6 and 8
"""
import collections
import json
import multiprocessing as mp
import os
import sys

import numpy as np
from flint import fmpz_poly

import moment_measures as MM
import reduction as R
from exponent_one_checks import S_of, polys
from lattice_view import load_pairs

HERE = os.path.dirname(os.path.abspath(__file__))
FAIL = []


def expect(name, got, want):
    ok = (got == want)
    print('   EXPECT %-66s %s  (computed %s)' % (name, 'ok' if ok else 'FAILED, expected %s' % (want,), got))
    if not ok:
        FAIL.append(name)


def outside(poly):
    """roots of modulus > 1.001 of a polynomial given by ascending integer coefficients (double precision)"""
    rts = np.roots([float(x) for x in poly[::-1]])
    return sorted(rts[np.abs(rts) > 1.001], key=lambda z: z.real)


def part_a():
    print('Part A: tau_(m-1) < tau_m for the pairs of the lists')
    tot = collections.Counter()
    worst = None
    for P, m, th in load_pairs():
        P = [int(x) for x in P]
        up = outside(S_of(P, m))
        assert len(up) == 1 and abs(up[0].imag) < 1e-9
        tau = up[0].real
        down = outside(S_of(P, m - 1))
        tot['pairs'] += 1
        tot['m = %d' % m if m <= 3 else 'm >= 4'] += 1
        if len(down) == 0:
            tot['the exponent below gives no number'] += 1
            continue
        assert len(down) == 1 and abs(down[0].imag) < 1e-9
        sigma = down[0].real
        tot['the exponent below gives a number'] += 1
        if sigma < tau - 1e-9:
            tot['tau_(m-1) < tau_m'] += 1
        else:
            tot['tau_(m-1) >= tau_m'] += 1
        if worst is None or tau - sigma < worst[0]:
            worst = (tau - sigma, P, m, sigma, tau)
    print('  ', dict(tot))
    print('   smallest difference tau_m - tau_(m-1): %.6f for m = %d, P = %s (%.9f < %.9f)' % (worst[0], worst[2], worst[1], worst[3], worst[4]))
    expect('pairs of the lists with tau_(m-1) >= tau_m', tot['tau_(m-1) >= tau_m'], 0)
    expect('pairs of the lists, of which the exponent below gives a number', (tot['pairs'], tot['the exponent below gives a number']), (615, 15))
    # the family of the note (degree 2..12): pairs (P, 2) of mass < 1/2, so that (P, 1) gives a number
    fam = collections.Counter()
    gap = None
    for c, kind, cm in R.family():
        if kind != 'C':
            continue
        eps, S1, S2 = polys(c)
        t1 = R.largest_real_root(S1)
        t2 = R.largest_real_root(S2)
        fam['pairs'] += 1
        ok = (t1 is not None and t2 is not None and 1 < t1 < t2 - 1e-9)
        fam['1 < tau_1 < tau_2'] += ok
        if ok and (gap is None or t2 - t1 < gap[0]):
            gap = (float(t2 - t1), c, float(t1), float(t2))
    print('   family of %d pairs (P, 2) of mass < 1/2: 1 < tau_1 < tau_2 for %d of them; smallest difference %.6f for P = %s (%.9f < %.9f)'
          % (fam['pairs'], fam['1 < tau_1 < tau_2'], gap[0], gap[1], gap[2], gap[3]))
    expect('family: pairs, pairs with 1 < tau_1 < tau_2', (fam['pairs'], int(fam['1 < tau_1 < tau_2'])), (5491, 5491))


def job(args):
    M, I = args
    out, nodes, width = MM.measures(M, I)
    res = []
    for o in out:
        if o['pair'] or o['atom_at_2']:
            continue
        res.append(dict(c=str(o['c']), m=o['m'], Pp=[int(x) for x in o['Pp']], supplement=list(o['supplement'])))
    return res


def part_b(I, workers):
    print('Part B: the measures which violate the inequality, supplements Phi_j, j in %s' % list(I))
    known = json.load(open(os.path.join(HERE, 'out', 'known47.json')))
    byM = {tuple(k['M']): k for k in known}
    first_outside = min(float(k['value']) for k in known if not k['level1'])
    with mp.Pool(workers) as pool:
        res = pool.map(job, [(k['M'], I) for k in known], chunksize=1)
    tot = collections.Counter()
    for k, bad in zip(known, res):
        tau = float(k['value'])
        for o in bad:
            Pp, m = o['Pp'], o['m']
            tot['measures'] += 1
            tot['m\' = 2'] += (m == 2)
            S1 = S_of(Pp, m - 1)
            o1 = outside(S1)
            ident = None
            for p, e in fmpz_poly(S1).factor()[1]:
                c = tuple(int(x) for x in p.coeffs())
                if c in byM:
                    ident = byM[c]
            one = (len(o1) == 1 and abs(o1[0].imag) < 1e-9)
            sigma = o1[0].real if one else None
            tot['s_rho g has one eigenvalue outside the unit circle'] += one
            if one:
                tot['sigma < tau'] += (sigma < tau - 1e-9)
                tot['sigma is one of the 41 numbers'] += bool(ident and ident['level1'] and abs(float(ident['value']) - sigma) < 1e-8)
                tot['sigma above the first number which no exponent >= 2 produces'] += (sigma > first_outside)
            print('   tau = %s (produced with an exponent >= 2: %-5s) supplement %-8s c\' = %-7s m\' = %d  deg P\' = %2d  sigma = %s%s'
                  % (k['value'][:12], k['level1'], o['supplement'], o['c'], m, len(Pp) - 1,
                     'none' if sigma is None else '%.10f' % sigma, '' if not ident else '  = the known number %s' % ident['value'][:12]))
    print('  ', dict(tot))
    got = tuple(int(tot[key]) for key in ('measures', 'm\' = 2', 's_rho g has one eigenvalue outside the unit circle', 'sigma < tau',
                                          'sigma is one of the 41 numbers', 'sigma above the first number which no exponent >= 2 produces'))
    quoted = {(2, 3, 4, 6): (49, 49, 49, 49, 49, 2)}
    if tuple(I) in quoted:
        expect('measures, with m\' = 2, with a number sigma, sigma < tau, sigma among the 41, not forced', got, quoted[tuple(I)])
    else:
        print('   measures, with m\' = 2, with a number sigma, sigma < tau, sigma among the 41, not forced:', got)
        expect('sigma < tau whenever s_rho g has an eigenvalue outside the unit circle', got[3], got[2])


def main():
    I = tuple(int(x) for x in sys.argv[1].split(',')) if len(sys.argv) > 1 else (2, 3, 4, 6)
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    part_a()
    part_b(I, workers)
    print('ALL CHECKS PASSED' if not FAIL else 'FAILED: %s' % FAIL)
    sys.exit(0 if not FAIL else 1)


if __name__ == '__main__':
    main()
