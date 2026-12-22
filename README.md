# Salem's construction with exponent one: reflections hidden in the lattice of a pair

Preprint, **version 2 of 22 December 2026**, **not refereed**. This repository:
https://github.com/elezior/salem-exponent-one .
Zenodo, all versions: [doi:10.5281/zenodo.25514173](https://doi.org/10.5281/zenodo.25514173) (version 1:
doi:10.5281/zenodo.25514174; version 2: doi:10.5281/zenodo.25515964).

Author: Timothy Alec Salem (independent researcher). Written with the assistance of an AI system (Claude,
Anthropic), under the author's direction.

## Where this stands

Let `P` be the minimal polynomial of a Pisot number. Salem's construction takes the roots larger than 1 of the
polynomials `z^m P(z) ± P*(z)`.

- For `m >= 2` these roots are at least Lehmer's number 1.17628... This was **first announced by S. Chen**
  (doi:10.5281/zenodo.25412357, 19 December 2026) and proved independently in doi:10.5281/zenodo.25512688
  (22 December 2026). Both are preprints, not refereed.
- For `m = 1` one gets every Salem number (Boyd 1977), and nothing of the kind is known: this is Lehmer's problem
  for Salem numbers. **This note does not solve it.** It gives a criterion which settles some pairs `(P, 1)`,
  and it shows exactly where the criterion stops.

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

## Addendum of 22 December 2026 (after version 2)

File `ADDENDUM_2026-12-22.md` (in this repository only, not in the Zenodo record of version 2). Remark 23 says
"I do not know whether the inequality is general". It is: if the axis of an isometry `g` crosses the mirror of
a vector `rho` of positive norm, the spectral radius of `s_rho g` is smaller than that of `g` (a triangle
inequality in hyperbolic space). The addendum also records what was computed for the 49 measures which violate
the inequality (program `code/one_reflection_down.py`, log `logs/addendum/one_reflection_down.log`).

## What is not proved

- Nothing bounds the exponent 1 in general. The criterion is sufficient only. A number of the exponents
  `>= 2` can have representations `(P, 1)` without hidden root (2431 of the 2975 pairs of the test family;
  the `P_k` above; Example 18), and a Salem number which is not given by an exponent `>= 2` has no hidden root
  at all.
- The inequalities with Lehmer's number rest on doi:10.5281/zenodo.25512688 and on the preprints behind it,
  none of them refereed. So does the statement that the six numbers above are not given by an exponent `>= 2`.
- Theorem A of S. Chen's preprint asserts the inequality under condition (a) alone. It has not been verified
  here and it is not used. If it is correct, it applies to the three numbers of Example 22, to which nothing
  proved here applies.
- The searches with supplements cover the supplements stated, not all of them.
- Nothing here is formalised (no Lean file).

## The programs

Python 3 with `numpy` and `python-flint`.

    cd code
    python run_all.py            (about twelve minutes)
    python run_all.py --long     (also the four long searches with supplements, in parallel, one of them on many
                                  cores; about twenty minutes more on a machine with 28 threads)

Logs are written to `logs/` and `logs/long_runs/`. The logs of this repository are those of one run with
`--long` (22 December 2026): `logs/status_long.txt` lists the ten standard runs (95 comparisons) and the four
long ones, and ends with `ALL RUNS PASSED`. Every count quoted in the note is compared with the value computed
(lines `EXPECT`). `logs/long_runs/` also holds the logs of six earlier runs
`moment_measures.py one <i> 1,2,3,4,5,6,8,10,12` (the six numbers one at a time, same program); the run on the
47 numbers now contains them.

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
- `hidden_roots_axis.py`, `views_lib.py`, `lattice_view.py`, `reduction.py`, `two_exponents.py`, `salem_m.py`,
  `check_levels_of_powers.py` — modules (the last six are those of the repository
  https://github.com/elezior/salem-exponent-two, unchanged).
- `code/out/` — data: the 576 pairs with exponent 2 up to 13/10 and the pairs with exponent at least 3 of
  doi:10.5281/zenodo.25092717, the 159 pairs between 13/10 and 33/25 of doi:10.5281/zenodo.25512688, the 47
  rows of the list of known numbers, and the results of the searches with supplements.

## Files

- `salem_exponent_one.pdf`, `salem_exponent_one.tex` — the note, version 2.
- `code/`, `logs/` — programs, data and logs.
- Version 1 is the commit 11cfc5f of this repository and the Zenodo record 25514174.

## Licence

Text of the note: CC BY 4.0. Programs: Apache 2.0 (file `LICENSE`).

To the memory of my great-grandfather Raphaël Salem (1898–1963).
