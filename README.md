# Signs and asymptotics of twisted class-group moments at one

Manuscript, numerical verification and a Lean bridge file for the paper
*Signs and asymptotics of twisted class-group moments at one*.

For an imaginary quadratic field of discriminant `D = −d` with class group `G`, the paper studies
the twisted moments

    M_{r,D}(B) = h⁻¹ Σ_{ψ ≠ 1} ψ(B) L_K(1, ψ)^r,   B ∈ G.

It proves two main results:

* **Theorem 1.1:** at least `(1/r! − O(log log d / log d))·h` classes have `M_{r,D}(B) < 0`, for all
  `d ≤ X` outside `O(X^ε)` exceptions, and for every large `d` under GRH. For `r = 2` this gives
  negative centered correlations of Kronecker heights.
* **Theorem 1.2:** an effective formula `M_{r,D}([J]) = C_{r,D} T_{r,D}(m) − ℓ_D^r/h + O(d^{−1/2+ε})` for
  every fixed `r`, uniformly in primitive `J` of norm `m ≤ √d`.

## Contents

| Path | What |
|---|---|
| `paper/main.tex`, `paper/main.pdf` | the manuscript (anonymous version; see `\anonymoustrue`) |
| `AUDIT.md` | proof-by-proof audit, fixes made, items to check against sources |
| `verification/` | Python checks of every computable identity and bound; `results/` holds a full run |
| `lean/` | Lean 4 bridge: GRH (as Mathlib statement) ⇒ the hypothesis `Z_δ` of the paper |
| `lean-grh/` | optional: the bridge instantiated with the Lean proof in lsernau/grh-lean (not built in CI) |
| `scripts/check_upstream_statement.sh` | checks that our copied GRH statement matches grh-lean's |
| `.github/workflows/` | CI: Lean build + axiom check; numerical checks; LaTeX build |

## Numerical verification

    pip install numpy
    python3 verification/run_all.py           # full run, about 3 minutes
    python3 verification/run_all.py --quick   # about 15 seconds

Class groups are computed by composing ideal lattices. Characters come from diagonalizing
translation operators. `L(1, χ_D)` and `L′/L(1, χ_D)` use exact finite formulas (class number
formula, Lerch). None of these checks reuses the paper's arguments.

## Lean

    cd lean
    lake exe cache get
    lake build
    lake env lean scripts/Axioms.lean

`TwistedMoments.zeroFreeRect_all` takes the GRH statement as an explicit hypothesis. It does not
assume or prove GRH. The paper states Theorem 1.1 conditionally. Remark 4.3 discusses the
machine-checked proof of GRH in [lsernau/grh-lean](https://github.com/lsernau/grh-lean),
independently re-checked in [gmailbob/verify-RH-Lean](https://github.com/gmailbob/verify-RH-Lean).
No refereed account of that proof exists yet.

## Status

* Numerical checks: all pass (see `verification/results/`).
* LaTeX: builds without warnings.
* Lean bridge: CI builds it with Lean v4.35.0 and Mathlib `56a0058` (the pins of grh-lean). Its
  theorems depend only on `propext`, `Classical.choice` and `Quot.sound`, and the copied GRH
  statement matches upstream.
