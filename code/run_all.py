"""Runs the two test programs of the note "Salem's construction with exponent one: reflections hidden in the
lattice of a pair" and writes their outputs to ../logs.

    python run_all.py

Needs Python 3 with numpy and python-flint.  About one minute.
  exponent_one_checks.py   30       the 22 known pairs, the family of 2975 pairs, the lattices of the pairs of
                                    rank <= 30, the examples (every count quoted in the note is compared)
  exponent_one_raising.py  56 48    the proposition on raising (370 cases) and the family P_k (identities for
                                    11 <= k <= 56, crossed roots for 11 <= k <= 47)
The run is successful if both logs end with the line ALL CHECKS PASSED.
"""
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
LOGS = os.path.join(HERE, os.pardir, 'logs')
RUNS = [('exponent_one_checks', ['exponent_one_checks.py', '30']),
        ('exponent_one_raising', ['exponent_one_raising.py', '56', '48'])]


def main():
    os.makedirs(LOGS, exist_ok=True)
    lines = []
    ok = True
    for name, args in RUNS:
        t0 = time.time()
        log = os.path.join(LOGS, name + '.log')
        with open(log, 'w', encoding='utf-8') as fh:
            r = subprocess.run([sys.executable] + args, cwd=HERE, stdout=fh, stderr=subprocess.STDOUT)
        with open(log, encoding='utf-8') as fh:
            text = fh.read().strip().splitlines()
        last = text[-1] if text else ''
        good = (r.returncode == 0 and last == 'ALL CHECKS PASSED')
        ok = ok and good
        n_expect = sum(1 for s in text if s.lstrip().startswith('EXPECT'))
        n_bad = sum(1 for s in text if s.lstrip().startswith('EXPECT') and 'FAILED, expected' in s)
        good = good and n_bad == 0
        ok = ok and good
        line = '%-22s %s   exit %d, comparisons passed %d of %d, last line: %s   (%.0f s)' % (
            name, 'PASSED' if good else 'FAILED', r.returncode, n_expect - n_bad, n_expect, last, time.time() - t0)
        print(line, flush=True)
        lines.append(line)
    status = 'ALL RUNS PASSED' if ok else 'SOME RUN FAILED'
    print(status)
    with open(os.path.join(LOGS, 'status.txt'), 'w', encoding='utf-8') as fh:
        fh.write('\n'.join(lines + [status]) + '\n')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
