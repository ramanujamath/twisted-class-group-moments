# Optional: instantiating the bridge with grh-lean

This folder joins the bridge in `../lean` to the Lean proof of GRH for Dirichlet
L-functions in [lsernau/grh-lean](https://github.com/lsernau/grh-lean) (folder `grh/`, commit
`72fead102f663d5c7a407964a13dc0cf9d977207`, the commit re-verified by
[gmailbob/verify-RH-Lean](https://github.com/gmailbob/verify-RH-Lean)).

**Status: not built by us and not built in CI.** Building grh-lean takes one to two hours on
12 cores with 24 GB of memory. The file is a single application of a theorem whose type is
checked against upstream by `../scripts/check_upstream_statement.sh`.

To build:

    cd lean-grh
    lake exe cache get      # Mathlib cache; grh-lean itself is built from source
    lake build
    # last line of output: the axioms of TwistedMoments.zeroFreeRect_all_unconditional;
    # expected [propext, Classical.choice, Quot.sound]

The manuscript does not rely on this file. Theorem 1.1 is stated under GRH; Remark 4.3 explains
what follows if one accepts the machine-checked proof.
