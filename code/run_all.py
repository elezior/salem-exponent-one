"""Runs the test programs of the note "Salem's construction with exponent one: reflections hidden in the
lattice of a pair" (version 2) and writes their outputs to ../logs.

    python run_all.py            about twelve minutes
    python run_all.py --long     also the long searches of measures with cyclotomic supplements (four runs in
                                 parallel, one of them on many cores; about twenty minutes more; logs in
                                 ../logs/long_runs)

Needs Python 3 with numpy and python-flint.

  known47.py                        the 47 known Salem numbers below 1.3 (list checked) against the 576 pairs
  exponent_one_checks.py 30         the 22 known pairs, the family of 2975 pairs, the lattices of the pairs of
                                    rank <= 30, the examples (every count quoted in the note is compared)
  exponent_one_raising.py 56 48     the proposition on raising (370 cases) and the family P_k
  crossed_roots_raising.py 400 40 26   the roots crossed in the lattice of a raised pair (Proposition 16,
                                    Corollary 17): prediction from the base lattice against direct enumeration
  no_hidden_root_examples.py 3.0 12 13   pairs (P, 1) with a crossed root and no hidden root (Example 18)
  moment_measures.py lehmer         the ten measures of Lehmer's number
  moment_measures.py all47          the measures without supplement of the 47 numbers against the pairs
  moment_measures.py all47supp 2,3,4,6 8   the same with the supplements Phi_2, Phi_3, Phi_4, Phi_6
  outside_measures_details.py       the polynomials P' of the measures which violate the inequality
  three_numbers_lattices.py         the lattices of the three numbers of Example 22, built directly
with --long:
  moment_measures.py all47supp 1,2,3,4,5,6,8,10,12 N   the 47 numbers with all the cyclotomic polynomials of
                                    degree at most 4 (N processes)
  moment_measures.py one i J        the three numbers without measure, with the supplements tied to them by
                                    resultants (Lemma 21)
A run is successful if its log ends with the line ALL CHECKS PASSED and no comparison (lines EXPECT) failed.
"""
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
LOGS = os.path.join(HERE, os.pardir, 'logs')
RUNS = [('known47', ['known47.py']),
        ('exponent_one_checks', ['exponent_one_checks.py', '30']),
        ('exponent_one_raising', ['exponent_one_raising.py', '56', '48']),
        ('crossed_roots_raising', ['crossed_roots_raising.py', '400', '40', '26']),
        ('no_hidden_root_examples', ['no_hidden_root_examples.py', '3.0', '12', '13']),
        ('moment_measures_lehmer', ['moment_measures.py', 'lehmer']),
        ('moment_measures_all47', ['moment_measures.py', 'all47']),
        ('moment_measures_all47supp_2_3_4_6', ['moment_measures.py', 'all47supp', '2,3,4,6', '8']),
        ('outside_measures_details', ['outside_measures_details.py']),
        ('three_numbers_lattices', ['three_numbers_lattices.py'])]
WORKERS = str(max(2, (os.cpu_count() or 4) - 6))
# (name of the log, arguments, number of measures expected or None when the program compares itself)
LONG = [('moment_measures_all47supp_1_2_3_4_5_6_8_10_12', ['moment_measures.py', 'all47supp', '1,2,3,4,5,6,8,10,12', WORKERS], None),
        ('moment_measures_one_1_1_2_5_14_20_30', ['moment_measures.py', 'one', '1', '1,2,5,14,20,30'], 0),
        ('moment_measures_one_2_1_2_8_9_24_30', ['moment_measures.py', 'one', '2', '1,2,8,9,24,30'], 0),
        ('moment_measures_one_3_1_8_12_18_30', ['moment_measures.py', 'one', '3', '1,8,12,18,30'], 0)]


def check(log):
    with open(log, encoding='utf-8') as fh:
        text = fh.read().strip().splitlines()
    last = text[-1] if text else ''
    n_expect = sum(1 for s in text if s.lstrip().startswith('EXPECT'))
    n_bad = sum(1 for s in text if s.lstrip().startswith('EXPECT') and 'FAILED, expected' in s)
    return text, last, n_expect, n_bad


def main():
    os.makedirs(LOGS, exist_ok=True)
    lines = []
    ok = True
    total = 0
    for name, args in RUNS:
        t0 = time.time()
        log = os.path.join(LOGS, name + '.log')
        with open(log, 'w', encoding='utf-8') as fh:
            r = subprocess.run([sys.executable] + args, cwd=HERE, stdout=fh, stderr=subprocess.STDOUT)
        text, last, n_expect, n_bad = check(log)
        good = (r.returncode == 0 and last == 'ALL CHECKS PASSED' and n_bad == 0)
        ok = ok and good
        total += n_expect
        line = '%-34s %s   exit %d, comparisons passed %d of %d, last line: %s   (%.0f s)' % (
            name, 'PASSED' if good else 'FAILED', r.returncode, n_expect - n_bad, n_expect, last, time.time() - t0)
        print(line, flush=True)
        lines.append(line)
    lines.append('comparisons in all: %d' % total)
    print(lines[-1])
    if '--long' in sys.argv:
        ldir = os.path.join(LOGS, 'long_runs')
        os.makedirs(ldir, exist_ok=True)
        procs = []
        t0 = time.time()
        for name, args, want in LONG:
            log = os.path.join(ldir, name + '.log')
            fh = open(log, 'w', encoding='utf-8')
            p = subprocess.Popen([sys.executable] + args, cwd=HERE, stdout=fh, stderr=subprocess.STDOUT)
            procs.append((p, fh, log, name, want))
        for p, fh, log, name, want in procs:
            p.wait()
            fh.close()
            text, last, n_expect, n_bad = check(log)
            good = (p.returncode == 0 and last == 'ALL CHECKS PASSED' and n_bad == 0)
            if want is None:
                line = 'long run: %-48s %s   exit %d, comparisons passed %d of %d' % (
                    name, 'PASSED' if good else 'FAILED', p.returncode, n_expect - n_bad, n_expect)
            else:
                found = sum(1 for s in text if s.lstrip().startswith('FOUND'))
                good = good and found == want
                line = 'long run: %-48s %s   exit %d, measures found %d (expected %d)' % (
                    name, 'PASSED' if good else 'FAILED', p.returncode, found, want)
            ok = ok and good
            print(line, flush=True)
            lines.append(line)
        lines.append('long runs: %.0f s' % (time.time() - t0))
    status = 'ALL RUNS PASSED' if ok else 'SOME RUN FAILED'
    print(status)
    with open(os.path.join(LOGS, 'status_long.txt' if '--long' in sys.argv else 'status.txt'), 'w', encoding='utf-8') as fh:
        fh.write('\n'.join(lines + [status]) + '\n')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
