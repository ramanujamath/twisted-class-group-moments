# Audit of the manuscript

> This audit covers the version of November 26, 2026. Theorem and equation numbers refer to that
> version. It does not cover Theorem 1.1 and Section 5 of the December 7 version, which are new.

This audit covers the draft dated October 20, 2026 (`signs_twisted_moments_anonymous.pdf`) and
the rewrite in `paper/main.tex` (November 26, 2026). It has two parts. First, a line-by-line
reading of every proof. Second, numerical checks of every identity and bound that can be computed
(`verification/`, results in `verification/results/`). Equation numbers below refer to the
rewrite. The draft's numbers are given in brackets where they differ.

**Summary.** No mathematical error was found. Every exact identity that could be tested agrees
numerically to machine precision. The asymptotic statements behave as claimed in the range one
can compute. The rewrite fixes several presentation problems: notation clashes, unstated side
conditions, and one constant sharpened. It adds one new result (Proposition 3.2) and two remarks
(4.2, 4.3). A few citations still need checking against their sources (section C).

## A. Proof-by-proof reading

| Result | Verdict | Notes |
|---|---|---|
| (2.2) [10] reduction bounds | correct | `a_A ≤ √(d/3)` also checked numerically for d ≤ 20000. |
| Lemma 2.1, (2.3), (2.4) [11, 12] | correct | The arithmetic `4ρ/(1−ρ)² < 1/20` holds since `ρ ≤ e^{−π√3} < 0.005`. `(π/3 − 1/e)y − 1/20 ≥ y/2` and `πy/3 + 11/20 ≤ 2y` hold for `y ≥ √3/2`. **Fixed:** the draft used `r` for `e^{−2πy}`, which clashed with the moment order; renamed `ρ`. |
| Collision assertion of Lemma 2.1 | correct | Checked on about 1.1·10⁷ pairs of same-class primitive ideals. |
| (2.5) KLF, (2.6) [13, 14] | correct (cited) | Numerically exact: genus characters against `L(1,χ_{D1})L(1,χ_{D2})`, complex characters against smoothed lattice sums, and `μ_D` against Lerch's formula. |
| (2.8) [15] Fourier inversion | correct | **Clarified:** inversion gives `ψ̄(B)`; this agrees with `ψ(B)` because `L_D(ψ) = L_D(ψ^{-1})`. The rewrite states this. |
| Lemma 3.1 | correct | Exponents check: `y^β = (log d)^{1/5}`, and the left-edge error is `(log d)^{−4/5}(log log d)²`. **Added:** the circle `|s−1| = 1/log y` lies in the admissible region of the cited lemma because `2/log y < δ`. The draft used this without saying it. |
| Lemma 3.4 [3.2] | correct | Shifting to `Re s = −β` is legitimate: `ζ(2+2s)` has no zeros there, and (3.3) gives the bound up to height `d/2`. The constant `c_φ` contributes only to lower-order terms. The sandwich argument uses positivity. |
| (4.1)–(4.4) [23–26] | correct | `Y d^{−1/2}(log d)² = (log d)^{−2r−2}`, which is negligible against `ℓ_D^r ϑ_D ≫ (log d/log log d)^r ϑ_D`. |
| Proposition 4.1 (sign count) | correct | **Restructured:** the draft had this as an untitled paragraph ending in "□". It is now a numbered proposition, and the proof of Theorem 1.1 cites it. |
| Proof of Theorem 1.1 (exceptional set) | correct, citation to check | Count `X^{6δ}(log X)^C` with `δ < ε/12` gives `O(X^{ε/2+o(1)})`. The rectangle `\|Im s\| ≤ 2d ≤ 2X = Q` is contained in the density rectangle. See C1. |
| Lemma 5.1 | correct | Local factors re-derived. The split sum is `p^{−sk}[k + (1+q²)/(1−q²)]` with `q = p^{−s}`. Also checked numerically, both locally and globally (via ideal lattices). |
| Lemma 5.2 | correct | Diagonal and off-diagonal bookkeeping re-derived: `a a′ ≥ d/(4m)` for every omitted term, `\|y\| ≤ 2√(m/3)`, and the lattice sum is `≪ (mv)^{-1} + v^{-2}`. **Fixed:** the draft reused the letter `Y` (already the cut-off of Section 4); renamed `Y_m`. |
| Lemma 6.1 | correct | **Sharpened:** at a ramified prime the draft bounded odd/even by `O_r(q)` for `q ≤ 1/2`. Pairing coefficients gives `≤ rq` for all `q`, since `binom(n+r−1, r−1)/binom(n+r−2, r−1) = (n+r−1)/n ≤ r`. The local convolutions (6.2) were re-derived and checked numerically. |
| Proof of Theorem 1.2 | correct | The induction bound uses `h ≪ √d log d` for the `h‖e_r‖‖e_1‖` term. The treatment of non-minimal `J` for `r = 1` is fine. |
| (1.8) [8] special cases | correct | `C_2 = ζ(2)³L(2,χ)/ζ(4) = 5π²L(2,χ)/12` re-derived and checked numerically. |
| Relative asymptotic after (1.8) | correct | `d^{−1/2+ε}·m ≤ d^{−θ+ε}`; take `ε = θ/2`. |

## B. New material in the rewrite

* **Proposition 3.2** (prime-sum formula for `μ_D`). Proved by partial summation and the prime
  number theorem for `χ_D`. The constant is `L′/L(1,χ_D) − γ − 1`, from `−ζ′/ζ(s) = 1/(s−1) − γ + O(s−1)`.
  Checked numerically for six discriminants up to `x = 10⁷`. Errors are about `10⁻³`, consistent with
  the expected `x^{−1/2}`-type fluctuation.
* **Remark 4.2** (effectivity under `Z_δ`). The constants of Lemma 3.1 are effective, so under GRH
  `ℓ_D^r/h` can be absorbed effectively.
* **Remark 4.3** (machine-checked GRH). States plainly that the paper does not depend on it. The
  deduction GRH ⇒ `Z_δ` is formalized in `lean/TwistedMoments/Bridge.lean`.
* **Section 7** (numerical checks). Summarizes `verification/`.

## C. Items for the author to check against sources

These could not be checked here because the sources were not available in this session:

1. **Zero-density exponent.** The bound `Q^{6(1−α)}(log Q)^C` "used in the proof of
   [GS, Proposition 2.2]": confirm the exponent and that the count includes `|Im s| ≤ Q`.
   Any bound `Q^{c(1−α)+o(1)}` gives the theorem with `δ < ε/(2c)`.
2. **[GS, Lemma 2.1] hypotheses.** Confirm the range `|t| ≤ 3q` and the zero-free box of width
   `y + 3` used in Lemma 3.1.
3. **[Templier, Sections 2.3–2.4]** as the source for (2.6). The formula itself is confirmed
   numerically.
4. **Montgomery–Vaughan** chapter references in the proof of Proposition 3.2.
5. **AI-assistance statement.** It now mentions Claude. Edit it to match what you actually did.
6. **Anonymity.** `\anonymoustrue` withholds the repository link. Set `\anonymousfalse` for
   the public version.

## D. Numerical observations (not claims of the paper)

* Theorem 1.2: `√d·|b^{*r}([J]) − C_r T_r(m)|` grows like `(log d)^r`. The ratio stays in `[1, 5]`
  for `r ≤ 4` and `d ≤ 8·10⁵`. So the `d^ε` in the error term hides a power of `log d`.
* Theorem 1.1: observed proportions of negative moments are 0.67–0.88 for `r ≤ 4`, far above `1/r!`.
  They increase slowly with `d` for each `r`. The theorem's bound is not sharp in this range.
* The concentration cut-off `Y = √d/(log d)^{2r+4}` is below 1 for every computable `d`, so the
  mechanism of Section 4 cannot be observed directly.

## E. Lean

`lean/TwistedMoments/Bridge.lean` proves, from the statement `DirichletLNonvanishingRightOfHalf`
taken as a hypothesis, that every nontrivial (quadratic) Dirichlet character satisfies `Z_δ` for
`δ < 1/2` (respectively `< 1/10`) at any height. It was not compiled in this session, since no Lean
toolchain was available here. The GitHub Actions workflow `lean.yml` built it on the first push,
with Lean v4.35.0 and Mathlib `56a0058`, the pins of grh-lean: "Build completed successfully".
Both theorems depend only on `[propext, Classical.choice, Quot.sound]`, and the copied GRH
statement matches grh-lean's `Statements.lean` (`PASS: definitions agree`).
