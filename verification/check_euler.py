"""Checks of the Euler-factor statements (Sections 1.1, 5, 6).

  E1  local split identity of Lemma 5.1:
        sum_j p^{-s(|j|+|j+k|)} / (k=0 value) = p^{-ks}(1 + k(1-p^{-2s})/(1+p^{-2s})).
  E2  Lemma 5.1 globally: sum over primitive I of (N I . N(I o J))^{-s} = F_D(2s) R_{D,s}(m),
      with I o J computed as the primitive part of the ideal product (lattice HNF).
  E3  local convolution identities behind (6.2) at split, ramified and inert primes.
  E4  (6.2) globally, truncated:  sum_I w_r(I) w_s(I o J) = w_{r+s}(J).
  E5  the special cases (1.8):  C_1 = zeta(2), T_1(m) = 1/m, C_2 = 5 pi^2 L(2,chi)/12,
      T_2(p^k) = p^{-k}(1 + k (p^2-1)/(p^2+1)), T_2(p) = 2p/(p^2+1) at ramified p.
  E6  bounds (6.1):  1/m <= T_r(m) <= prod binom(k+r-1, r-1) p^{-k}  (split part).
"""
from __future__ import annotations

import argparse
import math
import sys
from functools import lru_cache

import numpy as np

from classgroup import ImagQuadField, factor, kronecker, primes_upto

FAIL = []


def report(name, ok, detail=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name} {detail}")
    if not ok:
        FAIL.append(name)


def a_rk(r: int, k: int, q: float, terms: int = 400) -> float:
    s = 0.0
    for n in range(terms):
        t = math.comb(n + r - 1, r - 1) * math.comb(n + k + r - 1, r - 1) * q ** (2 * n)
        s += t
        if t < 1e-30 * s:
            break
    return q ** k * s


def c_rp(r: int, p: int, chi: int) -> float:
    q = 1.0 / p
    if chi == 1:
        return a_rk(r, 0, q)
    if chi == 0:
        return ((1 - q) ** -r + (1 + q) ** -r) / 2
    return (1 - q * q) ** -r


class EulerData:
    def __init__(self, D: int, P: int = 200000):
        self.D = D
        self.primes = primes_upto(P)
        self.chi = {int(p): kronecker(D, int(p)) for p in self.primes}
        self._C = {}

    def C(self, r: int) -> float:
        if r not in self._C:
            logC = 0.0
            for p in self.primes:
                p = int(p)
                logC += math.log(c_rp(r, p, self.chi[p]))
            self._C[r] = math.exp(logC)
        return self._C[r]

    @lru_cache(maxsize=None)
    def T(self, r: int, n: int) -> float:
        val = 1.0
        for p, k in factor(n).items():
            ch = kronecker(self.D, p)
            q = 1.0 / p
            if ch == 1:
                val *= a_rk(r, k, q) / a_rk(r, 0, q)
            elif ch == 0:
                assert k == 1
                val *= ((1 - q) ** -r - (1 + q) ** -r) / ((1 - q) ** -r + (1 + q) ** -r)
            else:
                raise ValueError("inert prime in a primitive norm")
        return val


def primitive_ideals(K: ImagQuadField, N: int):
    out = []
    for n in range(1, N + 1):
        out.extend(K.primitive_ideals_of_norm(n))
    return out


def R_Ds(D: int, m: int, s: float) -> float:
    val = 1.0
    for p, k in factor(m).items():
        ch = kronecker(D, p)
        x = p ** (-s)
        if ch == 1:
            val *= x ** k * (1 + k * (1 - x * x) / (1 + x * x))
        elif ch == 0:
            val *= 2 * x / (1 + x * x)
    return val


def F_D(D: int, s: float, P: int = 200000) -> float:
    """sum r_D(n) n^{-s} = zeta(s) L(s,chi) / zeta(2s), Euler product."""
    val = 1.0
    for p in primes_upto(P):
        p = int(p)
        x = p ** (-s)
        ch = kronecker(D, p)
        val *= (1 - x * x) / ((1 - x) * (1 - ch * x))
    return val


def main(quick: bool):
    # E1 + E3 local identities
    worst1 = worst3 = 0.0
    for p in [2, 3, 5, 7, 11, 101]:
        for s in [0.6, 1.0, 1.7]:
            x = p ** (-s)
            base = sum(x ** (2 * abs(j)) for j in range(-400, 401))
            for k in range(0, 6):
                lhs = sum(x ** (abs(j) + abs(j + k)) for j in range(-400, 401)) / base
                rhs = x ** k * (1 + k * (1 - x * x) / (1 + x * x))
                worst1 = max(worst1, abs(lhs - rhs) / rhs)
        q = 1.0 / p
        for r in range(1, 5):
            for s_ in range(1, 4):
                for k in range(0, 5):
                    lhs = sum(a_rk(r, abs(j), q) * a_rk(s_, abs(j + k), q) for j in range(-60, 61))
                    worst3 = max(worst3, abs(lhs - a_rk(r + s_, k, q)) / a_rk(r + s_, k, q))
                # ramified: Z/2 convolution
                E = lambda t: ((1 - q) ** -t + (1 + q) ** -t) / 2
                O = lambda t: ((1 - q) ** -t - (1 + q) ** -t) / 2
                worst3 = max(worst3, abs(E(r) * E(s_) + O(r) * O(s_) - E(r + s_)) / E(r + s_),
                             abs(E(r) * O(s_) + O(r) * E(s_) - O(r + s_)) / O(r + s_))
                # inert
                worst3 = max(worst3, abs((1 - q * q) ** -r * (1 - q * q) ** -s_ - (1 - q * q) ** -(r + s_)))
    report("E1 local split factor of Lemma 5.1", worst1 < 1e-12, f"max rel err {worst1:.1e}")
    report("E3 local convolutions behind (6.2)", worst3 < 1e-12, f"max rel err {worst3:.1e}")

    # E2 Lemma 5.1 globally
    N = 1500 if quick else 5000
    worst2 = 0.0
    for D in [-23, -84, -103, -420]:
        K = ImagQuadField(D)
        ideals = primitive_ideals(K, N)
        Js = [f for f in ideals if f[0] <= 30][:12]
        for s in [1.5, 2.0]:
            FD = F_D(D, 2 * s)
            for J in Js:
                tot = 0.0
                for I in ideals:
                    prod, _ = K.ideal_product(I, J)
                    tot += (I[0] * prod[0]) ** (-s)
                rhs = FD * R_Ds(D, J[0], s)
                worst2 = max(worst2, abs(tot - rhs) / rhs)
    report("E2 Lemma 5.1 (truncated at N I <= %d)" % N, worst2 < 2e-3, f"max rel err {worst2:.1e}")

    # E4 (6.2) globally, truncated.  The tail of the sum over N I > N is ~ (log N)^c / N,
    # so we check that the error decreases at that rate as N doubles.
    errs = {}
    for NN in [N // 4, N // 2, N]:
        worst4 = 0.0
        for D in [-23, -84]:
            K = ImagQuadField(D)
            E = EulerData(D)
            ideals = primitive_ideals(K, NN)
            Js = [f for f in ideals if f[0] <= 12][:6]
            for (r, s_) in [(1, 1), (1, 2), (2, 2)]:
                ratio = E.C(r) * E.C(s_) / E.C(r + s_)
                for J in Js:
                    tot = 0.0
                    for I in ideals:
                        prod, _ = K.ideal_product(I, J)
                        tot += E.T(r, I[0]) * E.T(s_, prod[0])
                    worst4 = max(worst4, abs(ratio * tot - E.T(r + s_, J[0])) / E.T(r + s_, J[0]))
        errs[NN] = worst4
    vals = [errs[k] for k in sorted(errs)]
    ok4 = vals[-1] < 3e-2 and vals[1] < 0.7 * vals[0] and vals[2] < 0.7 * vals[1]
    report("E4 identity (6.2) (truncated)", ok4,
           "max rel err " + ", ".join(f"N={k}: {errs[k]:.1e}" for k in sorted(errs)) + " (decays like 1/N)")

    # E5 special cases (1.8)
    worst5 = 0.0
    for D in [-23, -84, -420, -1003]:
        E = EulerData(D)
        worst5 = max(worst5, abs(E.C(1) - math.pi ** 2 / 6) / (math.pi ** 2 / 6))
        L2 = 1.0
        for p in E.primes:
            L2 /= 1 - E.chi[int(p)] / float(p) ** 2
        worst5 = max(worst5, abs(E.C(2) - 5 * math.pi ** 2 * L2 / 12) / E.C(2))
        for n in range(1, 400):
            fac = factor(n)
            if any(kronecker(D, p) == -1 for p in fac) or any(kronecker(D, p) == 0 and k > 1 for p, k in fac.items()):
                continue
            worst5 = max(worst5, abs(E.T(1, n) - 1 / n) * n)
            pred = 1.0
            for p, k in fac.items():
                if kronecker(D, p) == 1:
                    pred *= p ** -k * (1 + k * (p * p - 1) / (p * p + 1))
                else:
                    pred *= 2 * p / (p * p + 1)
            worst5 = max(worst5, abs(E.T(2, n) - pred) / pred)
    report("E5 special cases (1.8)", worst5 < 1e-5, f"max rel err {worst5:.1e} (Euler products to 2e5)")

    # E6 bounds (6.1)
    ok6 = True
    for D in [-23, -84, -420]:
        E = EulerData(D, P=1000)
        for n in range(1, 600):
            fac = factor(n)
            if any(kronecker(D, p) == -1 for p in fac) or any(kronecker(D, p) == 0 and k > 1 for p, k in fac.items()):
                continue
            for r in range(1, 6):
                t = E.T(r, n)
                up = 1.0
                for p, k in fac.items():
                    up *= (math.comb(k + r - 1, r - 1) if kronecker(D, p) == 1 else r) / p ** k
                if not (t >= 1 / n * (1 - 1e-12) and t <= up * (1 + 1e-12)):
                    ok6 = False
    report("E6 bounds (6.1): 1/m <= T_r(m) <= explicit divisor bound", ok6)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    main(ap.parse_args().quick)
    sys.exit(1 if FAIL else 0)
