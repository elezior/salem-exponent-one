"""A count of lattice points against the measures found (22 December 2026).  HEURISTIC: this program proves nothing.

The measures of the note carried by exactly the roots y_1..y_N of a monic integer polynomial p (weights w_i > 0,
sum 1, integral moments) are the points of the lattice dual to {(f(y_1), .., f(y_N)) : f in Z[Y]} which lie in the
open simplex {w_i > 0, sum w_i = 1}.  The lattice has covolume 1/sqrt(disc p) and the simplex the volume
sqrt(N)/(N-1)!, in a hyperplane where the lattice has covolume sqrt(N)/sqrt(disc p).  So one "expects"

        E(p) = sqrt(disc p) / (N - 1)!

measures with this support.  The program compares E with the numbers of measures found by the exact search:
 1. without supplement, p = R (the trace polynomial), for the 47 known Salem numbers below 1.3;
 2. with supplements p = R * prod_{j in J} Psi_j, J a subset of {1,2,3,4,5,6,8,10,12};
 3. for the six numbers which no exponent >= 2 produces: the sum of E over all the subsets of the cyclotomic
    polynomials of degree at most 8.

    python expected_counts.py [file]      default out/measures47_1_2_3_4_5_6_8_10_12.json
"""
import json
import math
import os
import sys

import moment_measures as MM

HERE = os.path.dirname(os.path.abspath(__file__))
FAIL = []


def expect(name, got, want):
    ok = (got == want)
    print('   EXPECT %-72s %s  (computed %s)' % (name, 'ok' if ok else 'FAILED, expected %s' % (want,), got))
    if not ok:
        FAIL.append(name)


def ldisc(p):
    return math.log(abs(int(p.resultant(p.derivative())))) if p.degree() > 1 else 0.0


def lres(a, b):
    return math.log(abs(int(a.resultant(b))))


class Expected:
    def __init__(self, idx):
        self.idx = list(idx)
        self.ps = {j: MM.psi(j) for j in self.idx}
        self.dj = {j: self.ps[j].degree() for j in self.idx}
        self.dd = {j: 0.5 * ldisc(self.ps[j]) for j in self.idx}
        self.c = {(i, j): lres(self.ps[i], self.ps[j]) for i in self.idx for j in self.idx if i < j}

    def run(self, R):
        """sum of E over the subsets J of idx, and the sums by the degree of the supplement"""
        n = R.degree()
        a = {j: self.dd[j] + lres(R, self.ps[j]) for j in self.idx}
        base = 0.5 * ldisc(R)
        by = {}
        idx, c, dj = self.idx, self.c, self.dj

        def rec(k, S, val, N):
            if k == len(idx):
                by[N - n] = by.get(N - n, 0.0) + math.exp(base + val - math.lgamma(N))
                return
            rec(k + 1, S, val, N)
            j = idx[k]
            rec(k + 1, S + [j], val + a[j] + sum(c[(i, j)] for i in S), N + dj[j])

        rec(0, [], 0.0, n)
        return sum(by.values()), by


def main():
    name = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, 'out', 'measures47_1_2_3_4_5_6_8_10_12.json')
    known = json.load(open(os.path.join(HERE, 'out', 'known47.json')))
    rows = json.load(open(name))
    J0 = sorted(int(x) for x in os.path.basename(name).replace('measures47_', '').replace('.json', '').split('_'))
    found = {}
    found0 = {}
    for r in rows:
        v = r['value'][:12]
        found[v] = found.get(v, 0) + 1
        if len(r['p']) - 1 == len(r['M']) // 2:
            found0[v] = found0.get(v, 0) + 1
    ex0 = Expected([])
    exJ = Expected(J0)
    bydeg = {}
    print('value          degree   without supplement: expected, found     subsets of %s: expected, found' % J0)
    for k in known:
        R = MM.trace_poly(k['M'])
        v = k['value'][:12]
        e0 = ex0.run(R)[0]
        eJ = exJ.run(R)[0]
        f0, fJ = found0.get(v, 0), found.get(v, 0)
        b = bydeg.setdefault(k['deg'], [0, 0.0, 0, 0.0, 0])
        b[0] += 1; b[1] += e0; b[2] += f0; b[3] += eJ; b[4] += fJ
        print('%s   %2d   %8.3f  %3d      %9.2f  %3d' % (v, k['deg'], e0, f0, eJ, fJ))
    print('by degree: numbers; without supplement expected, found; with the supplements expected, found')
    for d in sorted(bydeg):
        b = bydeg[d]
        print('   degree %2d: %2d numbers   %7.2f  %3d      %8.2f  %3d' % (d, b[0], b[1], b[2], b[3], b[4]))
    s = [sum(b[i] for b in bydeg.values()) for i in range(5)]
    print('sums: without supplement expected %.1f, found %d; with the supplements expected %.1f, found %d' % (s[1], s[2], s[3], s[4]))
    expect('measures found without supplement and with the supplements', (s[2], s[4]), (217, len(rows)))
    expect('the sum of the expected numbers without supplement, rounded', round(s[1]), 227)
    big = [j for j in range(1, 200) if MM.psi(j).degree() <= 4]
    exB = Expected(big)
    print('the six numbers which no exponent >= 2 produces: sum of E over all the subsets of the Psi_j of degree <= 4, j in %s' % big)
    for k in known:
        if k['level1']:
            continue
        R = MM.trace_poly(k['M'])
        e, by = exB.run(R)
        print('   %s  degree %2d: without supplement %.4f, all the subsets %.4f; by the degree of the supplement: %s'
              % (k['value'][:12], k['deg'], by.get(0, 0.0), e, {m: round(x, 4) for m, x in sorted(by.items())}))
    print('ALL CHECKS PASSED' if not FAIL else 'FAILED: %s' % FAIL)
    sys.exit(0 if not FAIL else 1)


if __name__ == '__main__':
    main()
