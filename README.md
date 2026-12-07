# Signs and asymptotics of twisted class-group moments at one

Manuscript, numerical verification and a Lean bridge file for the paper
*Signs and asymptotics of twisted class-group moments at one*.

For an imaginary quadratic field of discriminant `D = −d` with class group `G`, the paper studies
the twisted moments

    M_{r,D}(B) = h⁻¹ Σ_{ψ ≠ 1} ψ(B) L_K(1, ψ)^r,   B ∈ G.

Main results:

* **Theorem 1.1 (under GRH for the class-group L-functions):** for each fixed `r`, all but `o(h)` classes
  satisfy `M_{r,D}(B) = −(1/r! + o(1)) ℓ_D^r/h`. So `M_{r,D}(B) < 0` for a proportion
  `1 − O(log log d / log d)` of the classes. For `r = 2`, the correlation of Kronecker heights at `z_A` and
  `z_{AB}` is typically half of the product of their means.
* **Theorem 1.2:** at least `(1/r! − O(log log d / log d))·h` classes have `M_{r,D}(B) < 0`, for all
  `d ≤ X` outside `O(X^ε)` exceptions, and for every large `d` under GRH for quadratic Dirichlet L-functions.
* **Theorem 1.4:** an effective formula `M_{r,D}([J]) = C_{r,D} T_{r,D}(m) − ℓ_D^r/h + O(d^{−1/2+ε})` for
  every fixed `r`, uniformly in primitive `J` of norm `m ≤ √d`.

## Contents

| Path | What |
|---|---|
| `paper/main.tex`, `paper/main.pdf` | the manuscript (anonymous version; see `\anonymoustrue`) |
| `AUDIT.md` | audit of the November 26 version (older numbering; does not cover Section 5), fixes made, items to check against sources |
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
assume or prove GRH. The current version of the paper does not use or mention the Lean files.
They concern only the hypothesis `Z_δ` used in Theorem 1.2.

## Status

* Numerical checks: all pass (see `verification/results/`).
* LaTeX: builds without warnings.
* Lean bridge: CI builds it with Lean v4.35.0 and Mathlib `56a0058` (the pins of grh-lean). Its
  theorems depend only on `propext`, `Classical.choice` and `Quot.sound`, and the copied GRH
  statement matches upstream.
