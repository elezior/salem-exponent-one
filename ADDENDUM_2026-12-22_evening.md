# Addendum of 22 December 2026, evening (after version 3): the exponent one for the Pisot numbers below 2

Not refereed. Written after version 3 of the note was posted; it is in this repository only, not in the Zenodo
record of version 3. Author: Timothy Alec Salem, with the assistance of an AI system (Claude, Anthropic).

**Version 4 of the note (22 December 2026, doi:10.5281/zenodo.25525497) contains this addendum as Section 12**
(Lemma A = Lemma 33, Theorem B = Theorem 34, Corollary C = Corollary 35, Proposition D = Proposition 36).

**Corrections and additions of 22 December 2026, 22:02 (+09:00), after a message of S. Chen, whom I thank.**

1. *A convention which this file forgot to repeat.* As in the note, a Pisot polynomial is not of the form
   `z^2 - a z + 1`. For such a polynomial `S_1 = (z + 1)P`, the pole `1/theta` cancels in `G`, and
   `(z^m P - eps P*)(theta) = 0`, not `< 0`. So the sentence after Corollary C ("Part (ii) holds for every Pisot
   polynomial, not only below 2") needs this convention. Corollary C itself is not affected: the roots of the
   polynomials `z^2 - a z + 1`, `a >= 3`, are larger than 2. Section 12 of version 4 is stated with the
   convention. (Pointed out by S. Chen.)
2. *Corollary C with the gap.* With Theorem D of S. Chen's preprint (doi:10.5281/zenodo.25412357), which gives
   for the exponents at least 2 that a root larger than 1 is Lehmer's number or is larger than 20/17, the same
   reduction gives: for a Pisot number smaller than 2 and every `m >= 1`, a root larger than 1 of
   `z^m P + eps P*` is Lehmer's number or is larger than 20/17. (Remark of S. Chen. I have not verified his
   Theorem D.)
3. *The example of point 4 below.* For `P = z^10 - z^9 - 2z^8 - z^7 + z^6 + z^5 + z^4 + z^3 - z - 1` one has
   `P = L` modulo 2 and `zP - P* = (z - 1)L`, so `G = z/(1 - z)` modulo 2: every coefficient `f_n`, `n >= 1`, is
   odd, hence different from 0, for all `n` and not only for `n <= 400`. (Observation of S. Chen.) I add: a pair
   `(P, 1)` with `|P(0)| = 1` has all its coefficients `f_n` odd exactly when `P = P*` modulo 2, and then its
   measure of total mass 2 is twice a measure of mass 1; so such a pair is not a new kind of object. Among the
   121 pairs of Lehmer's number without vanishing coefficient, 10 are of this kind (the example is one of
   them) and 111 are not. An example of the second kind:
   `P = z^10 - z^9 - 2z^8 - z^7 + z^6 + z^3 - z - 1`, `theta = 2.07563...`, `zP - P* = (z - 1)L`,
   `|f_n| = 1, 1, 1, 1, 2, 2, 2, 5, 5, 6, 7, 10, ...` (at least 1 for `n <= 2000`, by computation). The
   conclusion of point 4 stands.
4. *A wording in Remark 14 of the note:* "all the coefficients" means the coefficients of `x^n` for `n >= 1`
   (the constant term of the series is 0). (Pointed out by S. Chen.)

Remark 14 of the note says that Lehmer's conjecture for Salem numbers is equivalent to a statement about the
power series `xP/(xP + eps P*)` when all its coefficients are at least 1, and ends with "I do not know how to use
this". Here is a first use. Evaluating this series at the point `1/theta`, where `theta` is the Pisot number,
settles the exponent 1 for every Pisot number smaller than 2. The conclusion "at least Lehmer's number" rests on
Theorem 1 of the note, which is the theorem announced by S. Chen (doi:10.5281/zenodo.25412357) and proved
independently in doi:10.5281/zenodo.25512688; what is added here is only the reduction of the exponent 1 to the
exponents at least 2.

## Setting (Section 1 of the note, "The exponent one")

`P` is a Pisot polynomial: monic, with integer coefficients, `P(0) != 0`, one root `theta > 1`, the other roots
inside the unit circle. `P*(z) = z^d P(1/z)`, `eps = sign P(0)`, `S_1 = zP + eps P*`. We suppose that the pair
`(P, 1)` produces a number `tau_1 > 1`: the function `1/2 - xP/S_1` has the pole `1/tau_1` inside the unit
circle, and no other. Its coefficients are the integers `f_n = f_n(P, 1)`:

    1/2 + sum_{n >= 1} f_n x^n = 1/2 - x P(x)/S_1(x).

Known and used in the note (formula (1) there, `psi(n) = 1 + f_n(P,1) <= 1`, and the proof of Corollary 6, with
the references given there): `f_n <= 0` for every `n >= 1`, and `f_1 = -|P(0)|`. Put

    w = 1 + |P(0)|   (the level of the pair),        G(x) = x P(x)/S_1(x) = sum_{n >= 1} |f_n| x^n.

`lambda_L = 1.17628...` is Lehmer's number.

## Lemma A (the pole equation)

`tau_1 < theta`, and

    sum_{n >= 1} |f_n| theta^(-n) = 1.

**Proof.** `G` is a rational function whose power series has nonnegative coefficients, and `|f_1| >= 1`. Its only
pole inside the unit circle is `1/tau_1`. So the radius of convergence is `1/tau_1`; on the interval
`[0, 1/tau_1)` the function `G` is continuous and increasing, `G(0) = 0`, and `G(x)` tends to `+infinity` when
`x` tends to `1/tau_1` (a pole of a series with nonnegative coefficients, on its circle of convergence, at a
positive point). Hence there is exactly one `x_0` in `(0, 1/tau_1)` with `G(x_0) = 1`. Now

    1 - G(x) = eps P*(x)/S_1(x),

so `P*(x_0) = 0`. The roots of `P*` are the inverses of the roots of `P`: the number `1/theta`, and numbers of
modulus larger than 1. As `0 < x_0 < 1`, we get `x_0 = 1/theta`. So `1/theta < 1/tau_1` and `G(1/theta) = 1`. ∎

## Theorem B

Let `theta_w = (w + sqrt(w^2 - 4w + 8))/2`, the larger root of `X^2 - wX + (w - 2)`:
`theta_2 = 2`, `theta_3 = (3 + sqrt 5)/2 = 2.618...`, `theta_4 = 2 + sqrt 2 = 3.414...`.

**(a)** If `f_n != 0` for every `n >= 2`, then `theta > theta_w`; in particular `theta > 2`.

**(b)** If `theta <= theta_w` (in particular: if `theta < 2`), then `f_n = 0` for some `n >= 2`. When
`theta < theta_w`, the least such `n` is at most `N_0`, the least integer `N >= 2` with
`(w - 1)/theta + sum_{k=2..N} theta^(-k) > 1`. By Corollary 5 of the note, `tau_1` is then produced by a pair
with an exponent at least 2, and `tau_1 >= lambda_L`.

**Proof.** (a) `|f_1| = w - 1` and `|f_n| >= 1` for `n >= 2` give, with Lemma A,

    1 = sum |f_n| theta^(-n) >= (w - 1)/theta + sum_{n >= 2} theta^(-n) = (w - 1)/theta + 1/(theta (theta - 1)),

that is `theta^2 - w theta + (w - 2) >= 0`. The smaller root of this trinomial is smaller than 1 and `theta > 1`,
so `theta >= theta_w`. Equality would force `|f_n| = 1` for every `n >= 2`, so
`G = (w - 1)x + x^2/(1 - x)`, which has no pole inside the unit circle; but `G` has the pole `1/tau_1`.
(b) is the contrapositive of (a); if `f_n != 0` for `2 <= n <= N`, the same inequality cut at `N` gives
`(w - 1)/theta + sum_{k=2..N} theta^(-k) <= 1`. The last sentence is Corollary 5 of the note (level lowering:
Theorem 3 of doi:10.5281/zenodo.25382987, and Theorem 1 of the note). ∎

## Corollary C (the Pisot numbers below 2)

Let `theta` be a Pisot number smaller than 2, `P` its minimal polynomial, `eps = sign P(0)`, and `m >= 1`.

**(i)** If `z^m P + eps P*` has a root `tau > 1`, then `tau >= lambda_L`.

**(ii)** `z^m P - eps P*` is negative at `theta`; so it has a real root larger than `theta`, and no root in
`(1, theta]`.

So Salem's construction applied to a Pisot number smaller than 2 gives no number in the interval
`(1, lambda_L)`, whatever the exponent and the sign.

**Proof.** `|P(0)|` is the product of `theta` and of the moduli of the other roots, so `0 < |P(0)| < 2`:
`P(0) = +1` or `-1`, and `w = 2`, `theta_w = 2`. (i) For `m >= 2` this is Theorem 1 of the note. For `m = 1`,
`(P, 1)` produces `tau`, and Theorem B (b) applies. (ii) `P*(1/theta) = 0`, so
`S_1(1/theta) = P(1/theta)/theta`. The polynomial `S_1` has the value `eps` at 0 and no root in `(0, 1/theta]`:
its only possible root in `(0, 1)` is `1/tau_1`, which is larger than `1/theta` by Lemma A. So
`eps P(1/theta) > 0`, and `(z^m P - eps P*)(theta) = -eps theta^d P(1/theta) < 0`. A polynomial `z^m P +- P*`
has at most one root outside the unit circle (Salem). Finally `theta > lambda_L`, because no Pisot number is
smaller than 1.3247 (Siegel). ∎

Part (ii) holds for every Pisot polynomial, not only below 2.

## Proposition D (an inequality in the other direction)

    theta - (w - 1)/theta <= w + tau_1 + 1/tau_1.

For `w = 2` and `tau_1 < lambda_L` this gives `theta < 4.2612`.

**Proof.** Notation of Section 1 of the note: `Lambda` is the Lorentzian lattice of the pair `(P, 2)`, `V` its
second isometry, of spectral radius `tau_1 = e^l`, `alpha_n = V^n v_0`, and the norm of `alpha_0 - alpha_n` is
`4 - 2 psi(n) = 2 - 2 f_n = 2(1 + |f_n|)`. Write `alpha_0 = h + e`, with `h` in the plane of the eigenvalues
`tau_1`, `1/tau_1` of `V` and `e` in its orthogonal complement, which is positive definite. The norm of
`(1 - V^n) h` is `2 a (cosh(nl) - 1)` with `a = -<h, h>`. As `1 - V^n = (1 + V + ... + V^(n-1))(1 - V)` and `V`
is an isometry of a positive definite space on the complement, the norm of `(1 - V^n) e` is at most `n^2` times
the norm of `(1 - V) e`, which is `2w - 2a (cosh l - 1) >= 0` (the norm of `alpha_0 - alpha_1` is
`2 - 2 f_1 = 2w`). With `U_n = (cosh(nl) - 1)/(cosh l - 1) >= n^2` this gives, in all cases,

    1 + |f_n| <= w U_n        (n >= 1).

Now `sum_{n >= 1} U_n theta^(-n) = theta (theta + 1)/((theta - 1)(theta^2 - y theta + 1))` with
`y = tau_1 + 1/tau_1` (valid because `theta > tau_1`), and Lemma A gives

    1 <= w theta (theta + 1)/((theta - 1)(theta^2 - y theta + 1)) - 1/(theta - 1),

which is `theta^2 - (y + w) theta - (w - 1) <= 0`. ∎

## What this says, and what it does not

1. Every Pisot number smaller than 2 is a unit, and there are infinitely many of them (they accumulate at
   1.618..., at other points, and at 2). For all of them the exponent 1 gives nothing new: each Salem number
   which it produces with the sign `eps` is also produced with an exponent at least 2, by another Pisot
   polynomial; and the other sign gives a number larger than `theta`.
2. With Corollary 6 of the note: a Salem number smaller than Lehmer's number, if there is one, is produced with
   the exponent 1 only by Pisot polynomials with `theta > theta_w >= 2`; and by Proposition D, when
   `|P(0)| = 1`, with `theta < 4.2612`. The same lower bound `theta > theta_w` holds for every pair `(P, 1)` which
   produces one of the six known Salem numbers below 1.3 that no exponent at least 2 produces.
3. The question for the unit Pisot numbers larger than 2 (`LevelTwoQuestion` in the Lean package
   https://github.com/elezior/salem-lean, file `SalemLean/ExponentOne.lean`) stays open, and nothing here
   bears on Lehmer's conjecture in general.
4. The bound would be attained above 2 as well. Lehmer's number itself is produced with the exponent 1 by
   unit Pisot polynomials without any vanishing coefficient `f_n`, for example

       P = z^10 - z^9 - 2z^8 - z^7 + z^6 + z^5 + z^4 + z^3 - z - 1,   theta = 2.01606...,
       zP - P* = (z - 1) L(z),    |f_n| = 1 for n <= 7,  |f_8| = 3,

   where `L` is Lehmer's polynomial. The program `level2_probe.py` finds 127 pairs `(P, 1)` with `|P(0)| = 1`
   and `S_1 = L` or `(z - 1) L` (it lists the positive measures of total mass 2 with integral moments on the five
   conjugates of `lambda_L + 1/lambda_L` and rebuilds `P` from each of them; I have not written the proof that
   this list is complete). 121 of them have no vanishing coefficient `f_n` for `2 <= n <= 400`. So "no
   vanishing coefficient" does not make the number larger.
5. Lemma A is elementary, and I do not claim that it is new; I have not found Theorem B or Corollary C stated.
   The searches made are listed below.

## Checks by computer

All in `code/`, logs in `logs/addendum_evening/`. Each program ends with `ALL CHECKS PASSED` or lists what failed.

- `theta_window_check.py`: on the 5491 Pisot polynomials of `code/out/typeC_scan.json` for which `(P, 1)` produces
  a number (degrees 2 to 12, levels 2 to 39; a scan of 18 December 2026, whose program `typeC_scan.py` is added
  here), with exact integer power series: the coefficients of `G` are nonnegative and the first is `w - 1` (5491 of 5491); `G(1/theta) = 1` to
  `1e-6` (5491); the 4936 pairs without vanishing coefficient have `theta > theta_w` (smallest `theta` by level:
  2.0398 for `w = 2`, 2.6645 for `w = 3`, 3.5708 for `w = 4`); the 105 pairs with `theta < theta_w` have a
  vanishing coefficient at some `n <= N_0` (the largest first index is 4); `1 + |f_n| <= w U_n` for `n <= 60`
  (5491); Proposition D (5491, with equality up to rounding in some cases of rank 3); the example of point 4.
- `pisot_below_two_check.py`: brute force over the monic polynomials with constant term `+-1`, degree 2 to 9
  with coefficients in `[-2, 2]` and degree 10 to 12 with coefficients in `[-1, 1]`: 256 Pisot polynomials with
  `theta < 2`. For 107 of them `zP + eps P*` has a root outside the unit circle (for the 149 others it is a
  product of cyclotomic polynomials; the cyclotomic factors are removed exactly before the roots are computed).
  In all the 107 cases: `tau_1 < theta`, the coefficients `|f_n|` are nonnegative, a coefficient vanishes at some
  `n <= N_0` (the largest first index is 4), and `tau_1 >= lambda_L`, with equality for 3 polynomials. For all the
  256, `zP - eps P*` has a real root larger than `theta`.
- `level2_probe.py - 10`: the measures of total mass 2 with integral moments on the conjugates of
  `tau + 1/tau`, for the six known Salem numbers of degree at most 10 (point 4; each polynomial `P` is rebuilt
  from its series and tested).

To run them: `python theta_window_check.py`, `python pisot_below_two_check.py`, `python level2_probe.py - 10`
(in `code/`; Python 3.12 with numpy and python-flint; about one minute in all). The data file
`code/out/typeC_scan.json` was produced by `code/typeC_scan.py` on 18 December 2026.

## Searches (22 December 2026, 20:21 to 20:23, Japan time)

Zenodo (the newest records for "Salem number"; the records of S. Chen and of Z. Huang as creators; one further
query timed out), arXiv (three queries on Salem numbers, Pisot numbers and Lehmer, sorted by date), GitHub (the
pull requests of lefttosolve2/open-math-agents for "Salem" and for "Pisot", repositories, code). Nothing on
Theorem B or Corollary C. I have not gone through the printed literature on Pisot numbers (Boyd; Bertin and
co-authors), where a statement of this kind could exist in another form.
