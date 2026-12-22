"""Runs the search of moment_measures.py for the 47 known Salem numbers below 1.3 with a supplement and SAVES the
measures themselves (support polynomial p in the variable y and the first moments), so that other programs can
study them without repeating the search (22 December 2026).

    python save_measures.py [j,j,...] [processes]      default 1,2,3,4,5,6,8,10,12 and 12

Output: out/measures47_<j_j_...>.json : list of dicts {index, deg, value, level1, M, p, s} (p ascending integer
coefficients, s = moments s_0 .. s_(deg p - 1)).
"""
import json
import multiprocessing as mp
import os
import sys
import time

import moment_measures as MM

HERE = os.path.dirname(os.path.abspath(__file__))


def job(args):
    idx, M, I = args
    Rp = MM.trace_poly(M)
    tau, beta = MM.beta_for(M)
    S = MM.Search(Rp, [MM.psi(j) for j in I], beta)
    S.run()
    out = []
    for p, s in S.found.values():
        out.append(dict(index=idx, p=[int(x) for x in p.coeffs()], s=[int(x) for x in s]))
    return idx, out, sum(S.nodes.values())


def main():
    I = tuple(int(x) for x in sys.argv[1].split(',')) if len(sys.argv) > 1 else (1, 2, 3, 4, 5, 6, 8, 10, 12)
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 12
    known = json.load(open(os.path.join(HERE, 'out', 'known47.json')))
    t0 = time.time()
    with mp.Pool(workers) as pool:
        res = pool.map(job, [(i, k['M'], I) for i, k in enumerate(known)], chunksize=1)
    rows = []
    for idx, out, nodes in sorted(res):
        k = known[idx]
        for o in out:
            o.update(deg=k['deg'], value=k['value'], level1=k['level1'], M=k['M'])
            rows.append(o)
        print('degree %2d  %s  measures %3d  nodes %d' % (k['deg'], k['value'][:12], len(out), nodes), flush=True)
    name = os.path.join(HERE, 'out', 'measures47_%s.json' % '_'.join(str(j) for j in I))
    with open(name, 'w') as fh:
        json.dump(rows, fh)
    print('measures: %d, written to %s  (%.0f s)' % (len(rows), os.path.basename(name), time.time() - t0))
    quoted = {(2, 3, 4, 6): 307, (1, 2, 3, 4, 5, 6, 8, 10, 12): 517}
    ok = True
    if tuple(I) in quoted:
        ok = (len(rows) == quoted[tuple(I)])
        print('   EXPECT %-72s %s  (computed %s)' % ('number of measures', 'ok' if ok else 'FAILED, expected %s' % quoted[tuple(I)], len(rows)))
    print('ALL CHECKS PASSED' if ok else 'FAILED')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
