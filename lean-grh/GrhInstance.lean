import Main
import TwistedMoments

/-!
# `Z_δ` for every quadratic character, from the grh-lean proof

`LFunction_ne_zero_of_half_lt_re` (grh-lean, `grh/src/Main.lean`) has type
`DirichletLNonvanishingRightOfHalf` from grh-lean's `Statements.lean`; our
`TwistedMoments.DirichletLNonvanishingRightOfHalf` is the same definition, so the two
types agree by unfolding.

This project is NOT built in CI: building grh-lean takes one to two hours on 12 cores
with 24 GB of memory.  See README.md for how to build it.
-/

/-- Every nontrivial quadratic Dirichlet character satisfies `Z_δ` (height `2N`) for every
`δ < 1/10`, by the machine-checked proof in grh-lean. -/
theorem TwistedMoments.zeroFreeRect_all_unconditional {δ : ℝ} (hδ : δ < 1 / 10) :
    ∀ (N : ℕ) [NeZero N] (χ : DirichletCharacter ℂ N),
      χ ≠ 1 → χ ^ 2 = 1 → TwistedMoments.ZeroFreeRect χ δ (2 * (N : ℝ)) :=
  TwistedMoments.zeroFreeRect_all LFunction_ne_zero_of_half_lt_re hδ

#print axioms TwistedMoments.zeroFreeRect_all_unconditional
