"""Checks of the exact identities in Sections 1-2 of the manuscript.

  T1  h(D) equals the class number formula  h = sqrt(d) L(1,chi_D)/pi.
  T2  reduction bounds (2.2) and height bounds (2.3), (2.4) of Lemma 2.1.
  T3  the mean height (2.6):  mu_D = (1/2) log d + L'/L(1,chi_D) + log 2 - gamma,
      with L'/L(1,chi_D) computed independently from Lerch's formula.
  T4  the Kronecker limit formula (2.5) for every genus character psi, against
      L_K(1, psi) = L(1, chi_{D1}) L(1, chi_{D2}),  D = D1 D2.
  T5  the Kronecker limit formula (2.5) for complex characters, against a
      smoothed lattice sum for L_K(1, psi) (coarse: relative error ~1e-3).
  T6  Fourier inversion (2.8) and the identity (1.3) for r = 2.
  T7  the collision assertion of Lemma 2.1: distinct primitive ideals in one
      class have product of norms >= d/4.
"""
from __future__ import annotations

import argparse
import math
import sys

import numpy as np

from classgroup import (EULER_GAMMA, ImagQuadField, L1_chi, fundamental_discriminants,
                        is_fundamental, kronecker, logderiv_L1)

FAIL = []


def report(name, ok, detail=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name} {detail}")
    if not ok:
        FAIL.append(name)


def genus_splittings(D):
    """Pairs (D1, D2), D1 > 1 fundamental, D2 = D/D1 fundamental (one per genus character)."""
    out = []
    for D1 in range(5, -D + 1):
        if (-D) % D1 == 0 and is_fundamental(D1):
            D2 = D // D1
            if is_fundamental(D2):
                out.append((D1, D2))
    return out


def genus_value(D, D1, form):
    a, b, c = form
    for x in range(0, 12):
        for y in range(0, 12):
            n = a * x * x + b * x * y + c * y * y
            if n > 0 and math.gcd(n, D) == 1:
                return kronecker(D1, n)
    raise RuntimeError("no coprime value")


def smoothed_LK1(K: ImagQuadField, psi, X: float):
    """sum_A psi(A) (1/2) sum'_{x,y} f_A(x,y)^{-1} exp(-f_A/X) ~ L_K(1, psi)."""
    total = 0j
    nmax = 40 * X
    for i, (a, b, c) in enumerate(K.forms):
        # f = a(x + b y/2a)^2 + d y^2/(4a); |y| <= sqrt(4 a nmax / d)
        ymax = int(math.sqrt(4 * a * nmax / K.d)) + 1
        ys = np.arange(-ymax, ymax + 1)
        s = 0.0
        for y in ys:
            xc = -b * y / (2 * a)
            rad = math.sqrt(max(nmax / a, 0)) + 1
            xs = np.arange(int(math.floor(xc - rad)), int(math.ceil(xc + rad)) + 1)
            f = a * xs * xs + b * xs * y + c * y * y
            f = f[f > 0].astype(float)
            s += np.sum(np.exp(-f / X) / f)
        total += psi[i] * s / 2
    return total


def main(quick: bool):
    dmax = 3000 if quick else 20000
    Ds = fundamental_discriminants(5, dmax)
    print(f"# {len(Ds)} fundamental discriminants -d, 5 <= d <= {dmax}")

    worst = dict(h=0.0, a=0.0, low=1e9, up=0.0, e12=0.0, mu=0.0, klf=0.0)
    for D in Ds:
        d = -D
        K = ImagQuadField(D)
        L1 = L1_chi(D)
        worst["h"] = max(worst["h"], abs(K.h - math.sqrt(d) * L1 / math.pi))
        a_vals = np.array([f[0] for f in K.forms], dtype=float)
        worst["a"] = max(worst["a"], (a_vals.max() ** 2) / (d / 3))
        H = K.heights()
        ratio = H * a_vals / math.sqrt(d)
        worst["low"] = min(worst["low"], ratio.min() * 4)
        worst["up"] = max(worst["up"], ratio.max())
        worst["e12"] = max(worst["e12"], np.abs(H - math.pi * math.sqrt(d) / (6 * a_vals)).max() / math.log(d))
        mu = H.mean()
        mu_formula = 0.5 * math.log(d) + logderiv_L1(D) + math.log(2) - EULER_GAMMA
        worst["mu"] = max(worst["mu"], abs(mu - mu_formula))
        # T4: genus characters
        bD = math.pi * H / math.sqrt(d)
        for D1, D2 in genus_splittings(D):
            psi = np.array([genus_value(D, D1, f) for f in K.forms])
            lhs = float(psi @ bD)
            rhs = L1_chi(D1) * L1_chi(D2)
            worst["klf"] = max(worst["klf"], abs(lhs - rhs) / abs(rhs))

    report("T1 class number formula", worst["h"] < 1e-6, f"max |h - sqrt(d)L(1)/pi| = {worst['h']:.2e}")
    report("T2 a_A <= sqrt(d/3)", worst["a"] <= 1 + 1e-12, f"max a_A^2/(d/3) = {worst['a']:.4f}")
    report("T2 (2.3) lower  H_A >= sqrt(d)/(4a_A)", worst["low"] >= 1, f"min 4 H a/sqrt(d) = {worst['low']:.4f}")
    report("T2 (2.3) upper  H_A <= sqrt(d)/a_A", worst["up"] <= 1, f"max H a/sqrt(d) = {worst['up']:.4f}")
    report("T2 (2.4) H_A = pi sqrt(d)/(6a) + O(log d)", worst["e12"] < 2, f"max |error|/log d = {worst['e12']:.4f}")
    report("T3 mean height (2.6)", worst["mu"] < 1e-8, f"max |mu_D - formula| = {worst['mu']:.2e}")
    report("T4 KLF (2.5), genus characters", worst["klf"] < 1e-9, f"max relative error = {worst['klf']:.2e}")

    # T5: complex characters, smoothed sums
    worst5 = 0.0
    for D in [-23, -47, -71, -56, -104, -199]:
        K = ImagQuadField(D)
        X = K.characters()
        bD = math.pi * K.heights() / math.sqrt(K.d)
        for k in range(1, K.h):
            psi = X[k]
            klf = psi @ bD
            sm = smoothed_LK1(K, psi, 4000.0)
            worst5 = max(worst5, abs(klf - sm) / abs(klf))
    report("T5 KLF (2.5), complex characters (smoothed sum)", worst5 < 5e-3, f"max relative error = {worst5:.2e}")

    # T6: Fourier inversion and (3)
    worst6 = 0.0
    worst3 = 0.0
    for D in [-23, -47, -84, -420, -3299, -5460, -9923, -15720][: 6 if quick else 8]:
        K = ImagQuadField(D)
        d, h, M = K.d, K.h, K.mult
        X = K.characters()
        H = K.heights()
        bD = math.pi * H / math.sqrt(d)
        LD = X @ bD  # L_D(psi)
        assert np.abs(LD.imag).max() < 1e-9  # L_K(1, psi) is real
        inv = np.array([K.inverse(i) for i in range(h)])
        conv = bD.copy()
        for r in range(1, 5):
            if r > 1:
                # (u*v)(B) = sum_A u(A) v(A^{-1} B)
                new = np.array([sum(conv[A] * bD[M[inv[A], B]] for A in range(h)) for B in range(h)])
                conv = new
            four = (X.conj().T @ (LD ** r)).real / h
            worst6 = max(worst6, np.abs(conv - four).max() / conv.max())
        # identity (1.3) with r = 2
        mu = H.mean()
        Kcorr = np.array([sum(H[A] * H[M[A, B]] for A in range(h)) for B in range(h)])
        M2 = ((X[1:].conj().T) @ (LD[1:] ** 2)).real / h
        worst3 = max(worst3, np.abs(M2 - math.pi ** 2 / d * (Kcorr - h * mu * mu)).max())
    report("T6 Fourier inversion (2.8), r = 1..4", worst6 < 1e-10, f"max relative error = {worst6:.2e}")
    report("T6 identity (1.3)", worst3 < 1e-10, f"max error = {worst3:.2e}")

    # T7: collision assertion
    bad = 0
    tested = 0
    for D in fundamental_discriminants(5, 1500 if quick else 6000)[::7]:
        K = ImagQuadField(D)
        d = K.d
        bound = int(d / 2)
        ideals = []
        for n in range(1, bound + 1):
            for f in K.primitive_ideals_of_norm(n):
                ideals.append((n, f, K.class_of(f)))
        by_class = {}
        for n, f, cl in ideals:
            by_class.setdefault(cl, []).append((n, f))
        for cl, lst in by_class.items():
            for i in range(len(lst)):
                for j in range(i + 1, len(lst)):
                    tested += 1
                    if lst[i][0] * lst[j][0] < d / 4:
                        bad += 1
    report("T7 collision bound (Lemma 2.1)", bad == 0, f"{tested} pairs of distinct same-class primitive ideals, {bad} below d/4")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    main(ap.parse_args().quick)
    sys.exit(1 if FAIL else 0)
