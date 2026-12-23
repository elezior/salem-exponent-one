# Salem's construction with exponent one: reflections hidden in the lattice of a pair

Preprint, **version 5 of 23 December 2026**, **not refereed**. This repository:
https://github.com/elezior/salem-exponent-one .
Zenodo, all versions: [doi:10.5281/zenodo.25514173](https://doi.org/10.5281/zenodo.25514173) (version 1:
doi:10.5281/zenodo.25514174; version 2: doi:10.5281/zenodo.25515964; version 3: doi:10.5281/zenodo.25520832; version 4:
doi:10.5281/zenodo.25525497; version 5: doi:10.5281/zenodo.25551891).

Author: Timothy Alec Salem (independent researcher). Written with the assistance of an AI system (Claude,
Anthropic), under the author's direction.

## Where this stands

Let `P` be the minimal polynomial of a Pisot number. Salem's construction takes the roots larger than 1 of the
polynomials `z^m P(z) ± P*(z)`.

- For `m >= 2` these roots are at least Lehmer's number 1.17628... This was **first announced by S. Chen**
  (doi:10.5281/zenodo.25412357, 19 December 2026) and proved independently in doi:10.5281/zenodo.25512688
  (22 December 2026). Both are preprints, not refereed.
- For `m = 1` one gets every Salem number (Boyd 1977), and nothing of the kind is known in general: this is
  Lehmer's problem for Salem numbers. **This note does not solve it.** It gives a criterion which settles some
  pairs `(P, 1)`, it shows exactly where the criterion stops, (version 4) it settles `m = 1` for all the
  Pisot numbers smaller than 2, by a reduction to the exponents at least 2, and (version 5) for the pairs with
  `|P(0)| = 1` whose coefficients are all odd, by the same kind of reduction. The other pairs with
  `|P(0)| = 1` and a Pisot number larger than 2 stay open.

## What is proved (version 1)

1. **Theorem 2 (a dictionary).** The numbers obtained with an exponent `m >= 2` are exactly the spectral radii of
   the isometries `g` of even Lorentzian lattices for which some root `rho` (a vector of norm 2) satisfies:
   (a) the axis of `g` crosses the mirror of `rho`; (b) `g` fixes no non-zero vector in the span of the
   `g^k rho`; (c) the vector `f_rho` with `(g - 1) f_rho = rho` has norm at most 1. Such a root determines the
   pair `(P, m)`, and the mass of the pair at 1 is `(1 - <f_rho, f_rho>)/2`.
2. **Theorem 4 (exponent one).** The number given by `(P, 1)` is the spectral radius of an isometry `V` of the
   lattice of `(P, 2)`. With `alpha_n = V^n v_0` and the integers `psi(n) = <alpha_0, alpha_n> = 1 + f_n(P,1)`:
   if a Laurent polynomial `h` with `h(1) = 0` satisfies (i) `N(h) = 2`, (ii) `h(tau) h(1/tau) < 0`,
   (iii) `N(b) <= 1 + b(1)^2/(1 - 2c)` for `b = h/(z - 1)`, then the number `tau` of `(P, 1)` is also given by an
   exponent at least 2; so it is at least Lehmer's number. Such a root is called a *hidden root*. The case
   `h = 1 - z^n` is the "level lowering" of doi:10.5281/zenodo.25382987 (Corollary 5).
3. **Proposition 7 (raising).** From a pair `(P_0, m_0)`, `m_0 >= 2`, and an integer `n >= 2` one gets a pair
   `(P, 1)` for the same number; and the polynomial `h` with `h = z - 1` modulo the characteristic polynomial of
   the first lattice and `h = 0` modulo `z^n - 1`, when it exists, is a hidden root which leads back to
   `(P_0, m_0)`. It exists exactly when a resultant is `±1`.
4. **Example 8.** With Lehmer's polynomial `L` and `C = z (z+1)(z^2+z+1)(1 - z^5)`, the polynomials `P_k` defined
   by `z P_k = z^(k-9) L + (z^(k-9) - 1) C`, `k >= 11`, are Pisot polynomials, and `(P_k, 1)` gives Lehmer's
   number. For `k >= 17` no coefficient `f_j(P_k, 1)` vanishes, so the level lowering never applies.

## What version 2 adds

5. **Proposition 16 (the roots crossed in the lattice of a raised pair).** When the mass of `(P_0, m_0)` is at
   least 1/2, the roots crossed by the axis of `V` in the lattice of the raised pair are exactly the images of
   the roots crossed in the lattice of `(P_0, m_0)` which are divisible by `1 + z + ... + z^(n-1)`; and such a
   root is a hidden root exactly when the root it comes from satisfies (c).
   **Corollary 17:** for the polynomials `P_k` the number of crossed roots in one period is 10, 1 or 0, with an
   explicit rule (10 when `1 + z + ... + z^(n-1)` is a unit modulo `L`, `n = k - 9`; 1 when it generates the
   ideal `(1 + z^2)`; 0 otherwise). For `2 <= n <= 400`: 10 roots for 21 values of `n`, one root for
   `n = 4, 8, 16, 20, 40`, none for the other 373 values.
6. **Example 18: a crossed root does not imply a hidden root.** For
   `P = z^8 - 4z^7 + z^6 - 2z^5 + 2z^4 - 3z^3 - z - 1` the pair `(P, 1)` gives 2.225867...; in the lattice of
   `(P, 2)` (rank 9) the axis of `V` crosses the mirror of exactly one root, and this root fails (iii). Version 1
   asked whether this can happen.
7. **Corollary 19 (the dictionary for measures).** The pairs with `m >= 2` which give `tau` are the probability
   measures `mu` with finite support in `[-2, 2) ∪ {tau + 1/tau}`, with integral moments and a mass at
   `tau + 1/tau`, such that `∫ d mu/(2 - y) <= 1/2`. **Proposition 20:** a measure which violates the
   inequality is Salem's construction applied to a polynomial with exactly two roots outside the unit circle,
   both real, one on each side of `tau`.
8. **An exact search of these measures** (tree of integral moments, exact arithmetic) for the 47 known Salem
   numbers below 1.3 (list of M. J. Mossinghoff):
   - without cyclotomic supplement: 217 measures; 181 satisfy the inequality, and they are **exactly** the pairs
     of the lists of doi:10.5281/zenodo.25092717 whose polynomial is the minimal polynomial of the number, for
     each of the 47 numbers (a check of those lists by an unrelated method); 36 violate it;
   - with all the cyclotomic polynomials of degree at most 4 as possible supplements (and the point 1): 517
     measures; 377 are pairs, and for each of the 47 numbers they are again **exactly** the pairs of those lists
     whose polynomial is the minimal polynomial times distinct cyclotomic polynomials of degree at most 4; of
     the 140 others, 62 have a mass at the point 1 and 78 violate the inequality;
   - **Example 22:** of the six known numbers which no exponent `>= 2` gives, three carry a measure (which
     violates the inequality): 1.281691... (degree 26), 1.298429... (degree 36), and 1.296210... (degree 34,
     with the cyclotomic supplement of order 6). So these three numbers are spectral radii of lattice isometries
     whose axis crosses the mirror of a root, and condition (c) of Theorem 2 cannot be dropped even if one only
     asks which numbers are obtained. For each of them, the exponent 1 of the same polynomial gives a number
     which *is* obtained with an exponent `>= 2` (Remark 23);
   - for the three other numbers (degrees 44, 40, 46) no measure was found with any supplement made of
     cyclotomic polynomials of degree at most 4, nor with the supplements of small degree which are tied to the
     number by a resultant (Lemma 21).

## What version 3 adds

9. **Theorem 24 (the interlacer).** A measure with atoms `y_1 > ... > y_N` (the roots of `p`) is the same thing
   as a monic integer polynomial `h` of degree `N - 1` whose roots separate the atoms (`h/p` is the Stieltjes
   transform of the measure; this description is in S. Chen's preprint). New here: up to factors `z - 1` and
   `z + 1`, `z^(N-1) h(z + 1/z)` **is the characteristic polynomial of `s_rho g`**, the product of the isometry
   and of the reflection in the root. So `h` is a product of cyclotomic factors and of at most one Salem
   factor, of a number `sigma < tau`; and the number `q = h(2)/p(2)` sorts the measures:
   `q <= 0`: a pair of mass at least 1/2, and `s_rho g` has spectral radius 1;
   `0 < q <= 1/2`: a pair of mass less than 1/2; `q > 1/2`: not a pair; in the last two cases `s_rho g` has
   the spectral radius `sigma`.
   **Corollary 25:** composing with the reflection in a crossed root always lowers the spectral radius (this
   was the addendum of version 2; it contains the monotonicity of Salem's sequences).
   **Example 26:** the ten measures of Lehmer's number are the ten vertices of the diagram `E10`.
   **Remark 28:** Lehmer's conjecture for Salem numbers, in these terms, is a statement about the *smaller*
   number `sigma` of the measures with `0 < q <= 1/2`.
10. **Propositions 29 and 30 (the trace lattice).** A measure defines a positive definite integral lattice
    `Z[Y]/(p)` with the form `∫ f g dmu`, on which multiplication by `Y` is a symmetric operator. When this
    lattice is `Z^N`, the operator is an integer symmetric matrix, and the published theorem of McKee and Smyth
    (Int. Math. Res. Not. 2012, arXiv:0907.0371: the Mahler measure of an integer symmetric matrix is 1 or at
    least Lehmer's number) applies to `tau` and to `sigma`.
    **Computed:** among the 47 known Salem numbers below 1.3, those which have a measure with trace lattice
    `Z^N` are exactly the 14 Salem numbers of the classification of McKee and Smyth. So below 1.3 there are
    three nested classes: 14 numbers (integer symmetric matrices), 41 numbers (Salem's construction with an
    exponent at least 2), at least 44 numbers (measures). The theorem for the exponents at least 2 is therefore
    not contained in that of McKee and Smyth.
11. **Remark 32 (a heuristic, not a theorem).** The number of measures without supplement is close to
    `sqrt(disc R)/(n-1)!` (a volume divided by a covolume): 226.8 expected and 217 found for the 47 numbers
    together. For the three numbers for which no measure is known this count is 0.018, 0.029 and 0.004.
12. **A larger search for these three numbers** (degrees 44, 40, 46): with all the cyclotomic polynomials of
    degree at most 6 as possible supplements (support of 47, 45 and 48 points) there is still no measure. These
    three runs are not in `run_all.py` (35 to 65 minutes each):
    `python moment_measures.py one <i> 1,2,3,4,5,6,7,8,9,10,12,14,18` for `i = 1, 2, 3`; their logs are in
    `logs/long_runs/`.

## What version 4 adds

13. **Section 12: the exponent 1 for the Pisot numbers below 2.** Let `(P, 1)` produce `tau_1`, let `theta`
    be the Pisot number of `P`, `w = 1 + |P(0)|` the level and `f_n` the coefficients of the function of the
    pair. **Lemma 33:** `tau_1 < theta` and `sum |f_n| theta^(-n) = 1`. **Theorem 34:** if no `f_n`, `n >= 2`,
    vanishes, then `theta > theta_w = (w + sqrt(w^2 - 4w + 8))/2 >= 2`; if `theta <= theta_w` a coefficient
    vanishes, so the number is also produced with an exponent at least 2 (Corollary 5) and is at least Lehmer's
    number. **Corollary 35:** for a Pisot number smaller than 2 the polynomials `z^m P +- P*` have no root in
    `(1, lambda_L)`, for every `m >= 1`. For `m = 1` this is a reduction to Theorem 1 (S. Chen;
    doi:10.5281/zenodo.25512688), not an independent proof of the inequality. **Proposition 36:**
    `theta - (w - 1)/theta <= w + tau_1 + 1/tau_1`. **Remark 37:** above 2 the question is open, and it is
    again a question at Lehmer's number exactly: Lehmer's number is produced by 121 pairs `(P, 1)` with
    `|P(0)| = 1` and no vanishing coefficient (a count by program; its completeness is not proved).

## What version 5 adds

14. **Section 13, Proposition 38 (doubles).** Let `(P, 1)` be a pair with `|P(0)| = 1` which produces a number
    `tau_1`. All its coefficients `f_n` are odd exactly when `P = P*` modulo 2. In that case, with `F` the
    function of the pair and `P_1 = (1 + x)/(1 - x)`, the function `(F + P_1/2)/2` is the function of a pair
    `(P', m')` with `m' >= 2` which produces the same number and whose mass at 1 is at least 1/4; so
    `tau_1 >= lambda_L` by Theorem 1. Conversely every pair with an exponent at least 2 and a mass at least 1/4
    at 1 has such a double. Of the 121 pairs of Remark 37, 10 are doubles and 111 are not; the polynomial
    displayed in version 4 was a double (of the pair `(z^3 - z - 1, 8)`), and Remark 37(4) now gives one which
    is not. For the 111 others, and for the pairs with `|P(0)| = 1` in general, the question stays open.
15. **Corrections after remarks of S. Chen**, whom I thank: the wording of Remark 14 (the coefficients of `x^n`,
    `n >= 1`); the case of a measure with a single atom in Theorem 24; after Corollary 35, the sharper
    conclusion which his Theorem D gives (the root is Lehmer's number or is larger than 20/17; not verified
    here). His remark that the coefficients of the example of version 4 are all odd is the starting point of
    Proposition 38. Remark 37(4) also shows that none of the coefficients of the 121 pairs vanishes, for any
    `n` (version 4 had checked `n <= 400`).
16. **A private communication of S. Chen (22 December 2026), quoted with his permission** in Section 9: for the
    three numbers of degrees 44, 40 and 46 for which no measure is known, a search of his own excludes every
    support with at most 86 trace nodes and every supplement made of cyclotomic polynomials `Phi_j` with
    `phi(j) <= 16`. These computations are his, are not published, and have not been verified here.

## Addendum of 22 December 2026 (after version 2; now contained in version 3)

File `ADDENDUM_2026-12-22.md`: the first proof that composing with the reflection lowers the spectral radius
(a triangle inequality in hyperbolic space), written between versions 2 and 3. Version 3 contains it
(Corollary 25, with a second proof) and proves what the addendum listed as an observation (that `s_rho g` has
an eigenvalue outside the unit circle when the measure violates the inequality). Program
`code/one_reflection_down.py`, log `logs/addendum/one_reflection_down.log`.

## Addendum of 22 December 2026, evening (after version 3; now contained in version 4)

File `ADDENDUM_2026-12-22_evening.md`: **the exponent 1 for the Pisot numbers below 2.** If `(P, 1)` produces
`tau_1` and `theta` is the Pisot number of `P`, then `sum |f_n(P,1)| theta^(-n) = 1` (Lemma A). So a pair
`(P, 1)` without vanishing coefficient `f_n`, `n >= 2`, has `theta > theta_w >= 2`, where `w = 1 + |P(0)|` and
`theta_w = (w + sqrt(w^2 - 4w + 8))/2` (Theorem B); and for every Pisot number smaller than 2, each Salem number
produced with the exponent 1 is also produced with an exponent at least 2, hence is at least Lehmer's number by
Theorem 1 (Corollary C: no number in `(1, lambda_L)` for any exponent and either sign). In the other direction
`theta - (w - 1)/theta <= w + tau_1 + 1/tau_1` (Proposition D). The question for the unit Pisot numbers larger
than 2 stays open; Lehmer's number itself is produced there by 121 pairs `(P, 1)` without vanishing coefficient
(with `S_1 = L` or `(z - 1)L`). Programs `code/theta_window_check.py`, `code/pisot_below_two_check.py`,
`code/level2_probe.py`, `code/typeC_scan.py` (which produced `code/out/typeC_scan.json`); logs in
`logs/addendum_evening/`. Version 4 contains it as Section 12 (Lemma A = Lemma 33, Theorem B = Theorem 34,
Corollary C = Corollary 35, Proposition D = Proposition 36).

## What is not proved

- Nothing bounds the exponent 1 in general (Section 12 treats only the Pisot numbers smaller than 2, and
  Section 13 only the pairs with `|P(0)| = 1` whose coefficients are all odd: 10 of the 121 pairs which produce
  Lehmer's number). The criterion is sufficient only. A number of the exponents
  `>= 2` can have representations `(P, 1)` without hidden root (2431 of the 2975 pairs of the test family;
  the `P_k` above; Example 18), and a Salem number which is not given by an exponent `>= 2` has no hidden root
  at all.
- The inequalities with Lehmer's number rest on doi:10.5281/zenodo.25512688 and on the preprints behind it,
  none of them refereed. So does the statement that the six numbers above are not given by an exponent `>= 2`.
- Theorem A of S. Chen's preprint asserts the inequality under condition (a) alone. It has not been verified
  here and it is not used. If it is correct, it applies to the three numbers of Example 22, to which nothing
  proved here applies.
- The searches with supplements cover the supplements stated, not all of them.
- For Section 12 I have not gone through the printed literature on Pisot numbers; a statement like Corollary
  35 for `m = 1` could exist there in another form. Its conclusion depends on a theorem of December 2026.
- Nothing here is formalised (no Lean file).

## The programs

Python 3 with `numpy` and `python-flint`.

    cd code
    python run_all.py            (about twenty minutes)
    python run_all.py --long     (also the long searches with supplements, five in parallel, two of them on
                                  many cores, then two analyses; about half an hour more on a machine with 28
                                  threads)

Logs are written to `logs/` and `logs/long_runs/`. `logs/status.txt` is the standard run of 23 December 2026
(version 5, seventeen runs); `logs/status_long.txt` and `logs/long_runs/` are the run with `--long` of
22 December 2026 (version 4; the long searches were not run again for version 5, which changes none of them).
Both end with `ALL RUNS PASSED`. Every count quoted in the note is compared with the value computed (lines
`EXPECT`). `logs/long_runs/` also holds the logs of six earlier runs
`moment_measures.py one <i> 1,2,3,4,5,6,8,10,12` (the six numbers one at a time, same program); the run on the
47 numbers contains them.

- `known47.py` — the 47 known Salem numbers below 1.3 (rows in `out/known47_rows.json`, copied from
  M. J. Mossinghoff's list "Small Salem numbers", web page last modified 5 June 2009, copy of 23 February 2021
  in the Internet Archive); every polynomial is checked (reciprocal, irreducible, one root outside the unit
  circle, value); 41 of them are given by the 576 pairs with exponent 2, six are not.
- `exponent_one_checks.py` — all the roots crossed by the axis in one period (program of
  doi:10.5281/zenodo.25377800), for the 22 known pairs of mass less than 1/2, a family of 2975 pairs, and the
  lattices of 538 pairs; 3406 roots: `P'` is a Pisot polynomial exactly when (c) holds.
- `exponent_one_raising.py` — Proposition 7 on 370 cases and Example 8 for `11 <= k <= 56`.
- `crossed_roots_raising.py` — Proposition 16 and Corollary 17: the ten roots of the lattice of
  `(z^3 - z - 1, 8)`; prediction against direct enumeration for `n <= 38` and for 3443 other cases.
- `no_hidden_root_examples.py` — Example 18 and thirteen other pairs with a crossed root and no hidden root.
- `moment_measures.py` — the search of the measures: `lehmer` (ten measures), `all47` (the 47 numbers without
  supplement, against the lists of pairs), `all47supp <j,j,...> <processes>` (the 47 numbers with supplements,
  against the lists of pairs), `one <i> <j,j,...>` (one of the six numbers with a supplement).
- `outside_measures_details.py` — the polynomials `P'` of the measures which violate the inequality, and the
  three numbers of Example 22.
- `three_numbers_lattices.py` — the lattices of the three numbers of Example 22 built directly from the
  polynomials `P'` (even, signature (r-1, 1), isometry, norm of `f`), without the search.
- `save_measures.py <j,j,...> <processes>` — the same search as `moment_measures.py`, saving the measures
  themselves (support polynomial and moments) in `out/measures47_<j_j_...>.json`.
- `interlacer_analysis.py <file>` (version 3) — for every saved measure: the interlacer `h`, its factors, `q`,
  the characteristic polynomial of `s_rho g` (Theorem 24), the trace lattice, its determinant and its vectors
  of norm 1 (Propositions 29 and 30); the ten interlacers of Lehmer's number against the diagram `E10`; the
  numbers with a trace lattice `Z^N` against the fourteen numbers of McKee and Smyth.
- `expected_counts.py` (version 3) — the heuristic count of Remark 32 against the measures found.
- `one_reflection_down.py` — Corollary 25 on data (the program of the addendum).
- `theta_window_check.py` (version 4) — Lemma 33, Theorem 34 and Proposition 36 on the 5491 pairs `(P, 1)` of
  `out/typeC_scan.json` (exact power series), and the example of Remark 37.
- `pisot_below_two_check.py` (version 4) — Corollary 35 by brute force on 256 Pisot polynomials with
  `theta < 2` (cyclotomic factors removed exactly).
- `level2_probe.py <supplement or -> <degree>` (version 4) — the pairs `(P, 1)` with `|P(0)| = 1` of the known
  numbers of small degree, found as measures of total mass 2; each `P` is rebuilt and tested (Remark 37).
- `doubles_check.py` (version 5) — Proposition 38 and Remark 37(4) on the 775 pairs `(P, 1)` with
  `|P(0)| = 1` of the six known numbers of degree at most 10: the coefficients are all odd exactly when
  `P = P*` modulo 2 (59 pairs); for each of these the pair `(P', m')` is rebuilt from the halved series and
  tested directly (exponent at least 2, one root outside, same Salem polynomial, same coefficients, mass at 1).
- `typeC_scan.py` — the scan of 18 December 2026 which produced `out/typeC_scan.json` (not run by
  `run_all.py`).
- `hidden_roots_axis.py`, `views_lib.py`, `lattice_view.py`, `reduction.py`, `two_exponents.py`, `salem_m.py`,
  `check_levels_of_powers.py` — modules (the last six are those of the repository
  https://github.com/elezior/salem-exponent-two, unchanged).
- `code/out/` — data: the 576 pairs with exponent 2 up to 13/10 and the pairs with exponent at least 3 of
  doi:10.5281/zenodo.25092717, the 159 pairs between 13/10 and 33/25 of doi:10.5281/zenodo.25512688, the 47
  rows of the list of known numbers, and the results of the searches with supplements.

## Files

- `salem_exponent_one.pdf`, `salem_exponent_one.tex` — the note, version 5 (29 pages).
- `code/`, `logs/` — programs, data and logs.
- Version 1 is the commit 11cfc5f of this repository and the Zenodo record 25514174; version 2 is the commit
  4491075 and the Zenodo record 25515964; version 3 is the commit b5c4e7c and the Zenodo record 25520832;
  version 4 is the commit 019cf2e and the Zenodo record 25525497.

## Licence

Text of the note: CC BY 4.0. Programs: Apache 2.0 (file `LICENSE`).

To the memory of my great-grandfather Raphaël Salem (1898–1963).
