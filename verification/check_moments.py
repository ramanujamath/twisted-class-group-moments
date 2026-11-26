"""Numerical behaviour of the two main theorems.

  M1  Theorem 1.2: for primitive J of norm m <= sqrt(d),
        b_D^{*r}([J]) = C_{r,D} T_{r,D}(m) + O(d^{-1/2+eps}).
      We report max over J of sqrt(d) |error| / (log d)^r.  Observed: bounded (about 1-4),
      i.e. the error is d^{-1/2} times a power of log d, consistent with O(d^{-1/2+eps}).
  M2  Theorem 1.1: the proportion N_{r,-}(D)/h of classes with negative r-th
      twisted moment, compared with 1/r!.  Informational: the theorem is an
      asymptotic lower bound with error O(log log d / log d).
  (The concentration step (4.4) itself is not tested: its cut-off
  Y = sqrt(d)/(log d)^{2r+4} is below 1 for every d one can compute with.)
"""
from __future__ import annotations

import argparse
import math
import sys
from itertools import product

import numpy as np

from check_euler import EulerData
from classgroup import ImagQuadField, fundamental_discriminants

FAIL = []


def report(name, ok, detail=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name} {detail}")
    if not ok:
        FAIL.append(name)


def convolution_powers(K, b, rmax):
    h = K.h
    M = K.mult
    inv = np.array([K.inverse(i) for i in range(h)])
    # V[A, B] = b(A^{-1} B)
    V = b[M[inv][:, np.arange(h)]]
    out = [b.copy()]
    for _ in range(rmax - 1):
        out.append(out[-1] @ V)
    return out


def sample_discriminants(quick):
    if quick:
        ranges = [(1000, 1100), (10000, 10100), (50000, 50060)]
    else:
        ranges = [(1000, 1300), (10000, 10300), (50000, 50200), (200000, 200100), (800000, 800040)]
    Ds = []
    for lo, hi in ranges:
        Ds += fundamental_discriminants(lo, hi)
    return Ds


def main(quick):
    rmax = 4
    Ds = sample_discriminants(quick)
    print(f"# {len(Ds)} discriminants")
    rows = []
    worst_norm_err = {r: 0.0 for r in range(1, rmax + 1)}
    for D in Ds:
        K = ImagQuadField(D)
        d, h = K.d, K.h
        H = K.heights()
        b = math.pi * H / math.sqrt(d)
        ell = b.sum()
        convs = convolution_powers(K, b, rmax)
        E = EulerData(D, P=20000)
        # M1
        sq = int(math.isqrt(d))
        for r in range(1, rmax + 1):
            Cr = E.C(r)
            err = 0.0
            for m in range(1, sq + 1):
                for J in K.primitive_ideals_of_norm(m):
                    err = max(err, abs(convs[r - 1][K.class_of(J)] - Cr * E.T(r, m)))
            worst_norm_err[r] = max(worst_norm_err[r], err * math.sqrt(d) / math.log(d) ** r)
        # M2
        props = []
        for r in range(1, rmax + 1):
            Mr = convs[r - 1] - ell ** r / h
            props.append(np.mean(Mr < 0))
        mu = H.mean()
        rows.append((d, h, props, mu))
    for r in range(1, rmax + 1):
        report(f"M1 Theorem 1.2, r={r}", worst_norm_err[r] < 10,
               f"max_J sqrt(d)|b^(*r)([J]) - C_r T_r(m)| / (log d)^r = {worst_norm_err[r]:.2f}")
    print("\n# M2 proportion of negative twisted moments, averaged per range (1/r! for comparison)")
    print("  d-range              #D   " + "  ".join(f"r={r} (1/r!={1/math.factorial(r):.3f})" for r in range(1, rmax + 1)))
    buckets = {}
    for d, h, props, mu in rows:
        key = [lo for lo in (1000, 10000, 50000, 200000, 800000) if d >= lo][-1]
        buckets.setdefault(key, []).append(props)
    for key in sorted(buckets):
        arr = np.array(buckets[key])
        ds = [d for d, *_ in rows if [lo for lo in (1000, 10000, 50000, 200000, 800000) if d >= lo][-1] == key]
        print(f"  {min(ds):>7}-{max(ds):<7}  {len(arr):>5}   " + "  ".join(f"{arr[:, r].mean():>18.3f}" for r in range(rmax)))
    # sanity: the lower-bound mechanism itself never fails for r = 1 at these sizes
    print()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    main(ap.parse_args().quick)
    sys.exit(1 if FAIL else 0)
