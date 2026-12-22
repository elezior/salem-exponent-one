# Salem's construction with exponent one: reflections hidden in the lattice of a pair

Preprint of 22 December 2026, **not refereed**. This repository: https://github.com/elezior/salem-exponent-one .
Zenodo, all versions: [doi:10.5281/zenodo.25514173](https://doi.org/10.5281/zenodo.25514173) (version 1:
doi:10.5281/zenodo.25514174).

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

## What is proved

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
   number. For `k >= 17` no coefficient `f_j(P_k, 1)` vanishes, so the level lowering never applies. The hidden
   root of Proposition 7 exists for `k - 9 = 2, 3, 5, 6, 7, 9, 10, 11, 13, 17, 18, 21, 23, 27, 29, 34, 37, 47,
   63, 65, 74` (the values up to 200). For `k = 21, 23, 24` and thirteen other values of `k <= 47` the axis
   crosses no mirror of a root: there the method says nothing, although the number is Lehmer's number.

## What is not proved

- Nothing bounds the exponent 1 in general. The criterion is sufficient only. A number of the exponents
  `>= 2` can have representations `(P, 1)` without hidden root (2431 of the 2975 pairs of the test family;
  the `P_k` above), and a Salem number which is not given by an exponent `>= 2` has no hidden root at all.
- The inequalities with Lehmer's number rest on doi:10.5281/zenodo.25512688 and on the preprints behind it,
  none of them refereed.
- Theorem A of S. Chen's preprint asserts the inequality under condition (a) alone. It has not been verified
  here and it is not used. If it is correct, what this note adds is that the number is given by an exponent at
  least 2, by a determined pair, and the exact conditions (b), (c) for this.
- Nothing here is formalised (no Lean file).

## The programs

Python 3 with `numpy` and `python-flint`. One command, about one minute:

    cd code
    python run_all.py

It runs the two programs below and writes `logs/exponent_one_checks.log`, `logs/exponent_one_raising.log` and
`logs/status.txt`. Every count quoted in the note is compared with the value computed (lines `EXPECT`): 51 and
27 comparisons, all passed; both logs end with `ALL CHECKS PASSED`.

- `exponent_one_checks.py` — for a lattice and an isometry, lists all the roots whose mirror is crossed by the
  axis in one period (program of doi:10.5281/zenodo.25377800), computes for each the integers
  `<rho, g^k rho>`, recovers the rational function, tests the polynomial `P'`, and compares the number exactly.
  Part 1: the 22 known pairs `(P, 2)` of mass less than 1/2 with a number up to 33/25 (145 roots, all hidden
  roots). Part 2: a family of 2975 pairs (1265 crossed roots; 1221 orthogonal to the fixed vector, of which 1180
  satisfy (iii) and give pairs, 41 do not and give no pair; 544 pairs with a hidden root, 109 of them without
  vanishing coefficient). Part 3: the lattices of 538 pairs with the isometry `U` (2040 roots, 1874 with (c)).
  Part 4: the examples of the note. In all, 3406 roots: `P'` is a Pisot polynomial exactly when (c) holds.
- `exponent_one_raising.py` — Proposition 7 on 370 cases (75 pairs, `n = 2..6`), and Example 8 for
  `11 <= k <= 56` (identities, Pisot test, coefficients up to index 3000, the root `h`), with the complete list
  of the crossed roots for `11 <= k <= 47`: 10 roots for 17 values of `k`, one root for 4 values, none for 16.
- `hidden_roots_axis.py`, `views_lib.py`, `lattice_view.py`, `reduction.py`, `two_exponents.py`, `salem_m.py`,
  `check_levels_of_powers.py` — modules (the last six are those of the repository
  https://github.com/elezior/salem-exponent-two, unchanged).
- `code/out/` — the lists of pairs used: the 576 pairs with exponent 2 up to 13/10 of
  doi:10.5281/zenodo.25092717 and the 159 pairs between 13/10 and 33/25 of doi:10.5281/zenodo.25512688.

## Files

- `salem_exponent_one.pdf`, `salem_exponent_one.tex` — the note (12 pages).
- `code/`, `logs/` — programs, data and the logs of the run of 22 December 2026.

## Licence

Text of the note: CC BY 4.0. Programs: Apache 2.0 (file `LICENSE`).

To the memory of my great-grandfather Raphaël Salem (1898–1963).
