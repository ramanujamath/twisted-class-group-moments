import Mathlib

/-!
# From GRH for Dirichlet L-functions to the hypothesis `Z_δ`

The manuscript "Signs and asymptotics of twisted class-group moments at one" proves its
sign theorem (Theorem 1.1) for every large discriminant `D = -d` satisfying

  `Z_δ` :  `L(s, χ_D) ≠ 0`  for  `1 - δ ≤ Re s ≤ 1`,  `|Im s| ≤ 2d`,

with a fixed `0 < δ < 1/10` (Section 3).  Its conditional clause says that GRH for
quadratic Dirichlet L-functions gives `Z_δ` for every `D`.  This file proves that step in
Mathlib's terms:

* `DirichletLNonvanishingRightOfHalf` is copied verbatim from the file
  `grh/src/Statements.lean` of <https://github.com/lsernau/grh-lean>
  (commit `72fead102f663d5c7a407964a13dc0cf9d977207`).  In that repository the theorem
  `LFunction_ne_zero_of_half_lt_re` has exactly this type.  The script
  `scripts/check_upstream_statement.sh` checks that the two definitions agree.
* `zeroFreeRect_of_nonvanishing` derives the zero-free rectangle for one nontrivial
  character, and `zeroFreeRect_all` derives `Z_δ` for every nontrivial quadratic
  character with the height `2N` used in the manuscript.

Nothing here assumes or proves GRH: the hypothesis is an explicit argument.  To obtain the
unconditional statement, pass `LFunction_ne_zero_of_half_lt_re` from grh-lean (see
`../lean-grh/README.md`).

Mathlib has no Dirichlet character named "Kronecker symbol of a fundamental discriminant",
so `χ_D` is represented by an arbitrary nontrivial character with `χ ^ 2 = 1`; this class
contains `χ_D` for every fundamental `D ≠ 1`.
-/

namespace TwistedMoments

/-- No Dirichlet L-function vanishes in `Re s > 1/2`, apart from the pole of the principal
character at `s = 1`.  Verbatim copy of the definition in grh-lean's `Statements.lean`. -/
def DirichletLNonvanishingRightOfHalf : Prop :=
  ∀ (N : ℕ) [NeZero N] (χ : DirichletCharacter ℂ N) (s : ℂ),
    1 / 2 < s.re → (χ ≠ 1 ∨ s ≠ 1) → DirichletCharacter.LFunction χ s ≠ 0

/-- The zero-free rectangle `1 - δ ≤ Re s ≤ 1`, `|Im s| ≤ H` for `L(s, χ)`.
For `χ = χ_D` and `H = 2d` this is the hypothesis `Z_δ` of Section 3 of the manuscript. -/
def ZeroFreeRect {N : ℕ} [NeZero N] (χ : DirichletCharacter ℂ N) (δ H : ℝ) : Prop :=
  ∀ s : ℂ, 1 - δ ≤ s.re → s.re ≤ 1 → |s.im| ≤ H → DirichletCharacter.LFunction χ s ≠ 0

/-- Non-vanishing in `Re s > 1/2` gives the zero-free rectangle for every `δ < 1/2` and
every height. -/
theorem zeroFreeRect_of_nonvanishing (hGRH : DirichletLNonvanishingRightOfHalf)
    {N : ℕ} [NeZero N] (χ : DirichletCharacter ℂ N) (hχ : χ ≠ 1)
    {δ : ℝ} (hδ : δ < 1 / 2) (H : ℝ) : ZeroFreeRect χ δ H := by
  intro s hs _ _
  have hre : (1 : ℝ) / 2 < s.re := by linarith
  exact hGRH N χ s hre (Or.inl hχ)

/-- The form used in Section 4.1 of the manuscript: under the hypothesis, every nontrivial
quadratic character modulo `N` satisfies `Z_δ` with height `2N`, for every `δ < 1/10`. -/
theorem zeroFreeRect_all (hGRH : DirichletLNonvanishingRightOfHalf)
    {δ : ℝ} (hδ : δ < 1 / 10) :
    ∀ (N : ℕ) [NeZero N] (χ : DirichletCharacter ℂ N),
      χ ≠ 1 → χ ^ 2 = 1 → ZeroFreeRect χ δ (2 * (N : ℝ)) := by
  intro N hN χ hχ _
  have hδ' : δ < 1 / 2 := by linarith
  exact zeroFreeRect_of_nonvanishing hGRH χ hχ hδ' _

end TwistedMoments
