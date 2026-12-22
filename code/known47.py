"""The 47 known Salem numbers below 1.3 against the numbers produced with the exponent 2 by the 576 pairs.

Source of the list: M. J. Mossinghoff, "Small Salem numbers" (web page, last modified 5 June 2009; copy of
23 February 2021 in the Internet Archive).  The rows (degree, value, first half of the coefficients) are in
out/known47_rows.json.  Every polynomial is checked here: reciprocal, irreducible, exactly one root outside the
unit circle, value of this root equal to the printed value.  Writes out/known47.json and out/six_outside.json.
"""
import json
import os
import sys

import numpy as np
from flint import fmpz_poly

from two_exponents import load_pairs, polys
from exponent_one_checks import salem_factor

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    rows = json.load(open(os.path.join(HERE, 'out', 'known47_rows.json'), encoding='utf-8'))
    known = []
    for r in rows:
        t = str(r).split()
        deg = int(t[0]); half = [int(x) for x in t[2:]]
        assert len(half) == deg // 2 + 1, (deg, len(half))
        full = half + half[-2::-1]
        assert len(full) == deg + 1 and full == full[::-1]
        p = fmpz_poly(full)
        c, fac = p.factor()
        assert len(fac) == 1 and fac[0][1] == 1, 'not irreducible: %s' % full
        rts = np.roots(full)
        outside = [z for z in rts if abs(z) > 1 + 1e-9]
        assert len(outside) == 1 and abs(outside[0].imag) < 1e-12
        assert abs(outside[0].real - float(t[1])) < 1e-10, (outside[0].real, t[1])
        known.append((deg, t[1], tuple(full)))
    ours = set()
    for c, th in load_pairs():
        eps, S1, S2 = polys(c)
        ours.add(tuple(int(x) for x in salem_factor(S2).coeffs()))
    print('the %d polynomials of the list: reciprocal, irreducible, one root outside the unit circle, values as printed' % len(known))
    print('distinct numbers produced with the exponent 2 by the 576 pairs:', len(ours))
    inl = [k for k in known if k[2] in ours]
    out = [k for k in known if k[2] not in ours]
    print('known numbers produced with the exponent 2: %d; not produced: %d' % (len(inl), len(out)))
    for deg, val, full in out:
        print('   degree %2d  %s  %s' % (deg, val[:14], list(full[:deg // 2 + 1])))
    extra = len([p for p in ours if p not in set(k[2] for k in known)])
    print('numbers of the 576 pairs which are not in the list of 47:', extra)
    json.dump([dict(deg=d, value=v, M=list(f)) for d, v, f in out], open(os.path.join(HERE, 'out', 'six_outside.json'), 'w'))
    json.dump([dict(deg=d, value=v, M=list(f), level1=(f in ours)) for d, v, f in known], open(os.path.join(HERE, 'out', 'known47.json'), 'w'))
    ok = (len(known) == 47 and len(ours) == 41 and len(inl) == 41 and len(out) == 6 and extra == 0
          and [k[0] for k in out] == [26, 44, 40, 46, 34, 36])
    print('ALL CHECKS PASSED' if ok else 'FAILED')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
