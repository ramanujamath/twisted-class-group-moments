"""Check of Proposition 3.2 (prime-sum formula for the mean Kronecker height):

    sum_{n <= x} Lambda(n) (1 - chi_D(n)) (1/n - 1/x)  -  log x
        ->  mu_D - (1/2) log d - log 2 - 1     (x -> infinity).

The left side is computed by sieving to x; mu_D is the mean of the Kronecker
heights over the reduced forms.  The difference should shrink as x grows
(under GRH like x^{-1/2} log^2 x).
"""
from __future__ import annotations

import argparse
import math
import sys

import numpy as np

from classgroup import ImagQuadField, kronecker, primes_upto

FAIL = []


def report(name, ok, detail=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name} {detail}")
    if not ok:
        FAIL.append(name)


def chi_table_primes(D, primes):
    d = -D
    # chi_D(p) depends on p mod |D| for p not dividing 2D... compute directly via residues
    res = np.array([kronecker(D, a) for a in range(d)], dtype=np.int8)
    chi = res[primes % d].astype(np.int64)
    # p = 2: Kronecker symbol is not periodic mod d when d is odd
    chi[primes == 2] = kronecker(D, 2)
    return chi


def weighted_sum(D, primes, chi, x):
    """sum_{n<=x} Lambda(n)(1-chi(n))(1/n - 1/x) over prime powers n = p^k."""
    total = 0.0
    sel = primes <= x
    p = primes[sel].astype(np.float64)
    c = chi[sel].astype(np.float64)
    logp = np.log(p)
    pk = p.copy()
    ck = c.copy()
    while True:
        mask = pk <= x
        if not mask.any():
            break
        total += np.sum(logp[mask] * (1 - ck[mask]) * (1 / pk[mask] - 1 / x))
        pk = pk * p
        ck = ck * c
    return total - math.log(x)


def main(quick):
    xs = [10 ** 5, 10 ** 6] + ([10 ** 7] if not quick else [])
    primes = primes_upto(max(xs))
    first, last = [], []
    for D in [-23, -163, -4003, -9907, -15707, -100003][: 5 if quick else 6]:
        K = ImagQuadField(D)
        mu = K.heights().mean()
        target = mu - 0.5 * math.log(K.d) - math.log(2) - 1
        chi = chi_table_primes(D, primes)
        errs = [abs(weighted_sum(D, primes, chi, x) - target) for x in xs]
        print(f"  D={D:>8}  target={target:+.6f}  " + "  ".join(f"|err|(x=1e{int(math.log10(x))})={e:.2e}" for x, e in zip(xs, errs)))
        first.append(errs[0]); last.append(errs[-1])
    ok = max(last) < 1e-2 and np.mean(last) < np.mean(first)
    report("P1 prime-sum formula for mu_D (Proposition 3.2)", ok,
           f"(mean error {np.mean(first):.1e} at x=1e5 -> {np.mean(last):.1e}; max final {max(last):.1e})")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    main(ap.parse_args().quick)
    sys.exit(1 if FAIL else 0)
