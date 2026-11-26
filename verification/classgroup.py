"""Class groups of imaginary quadratic fields, Kronecker heights, characters.

Pure Python + numpy (double precision).  Everything here is independent of the
manuscript's arguments: forms are composed through ideal lattices, characters
are found by diagonalising translation operators, and L-values come from exact
finite formulas (class number formula, Lerch's formula).
"""
from __future__ import annotations

import cmath
import math
from functools import lru_cache

import numpy as np

EULER_GAMMA = 0.57721566490153286060651209


# --------------------------------------------------------------------------
# Arithmetic helpers
# --------------------------------------------------------------------------
def is_squarefree(n: int) -> bool:
    n = abs(n)
    p = 2
    while p * p <= n:
        if n % (p * p) == 0:
            return False
        p += 1
    return True


def is_fundamental(D: int) -> bool:
    if D in (0, 1):
        return False
    if D % 4 == 1:
        return is_squarefree(D)
    if D % 4 == 0:
        m = D // 4
        return m % 4 in (2, 3) and is_squarefree(m)
    return False


def kronecker(D: int, n: int) -> int:
    """Kronecker symbol (D/n) for n >= 1."""
    if n == 0:
        return 1 if abs(D) == 1 else 0
    result = 1
    while n % 2 == 0:
        n //= 2
        if D % 2 == 0:
            return 0
        if D % 8 in (3, 5):
            result = -result
    # Jacobi symbol (D/n), n odd positive
    a = D % n
    m = n
    while a:
        while a % 2 == 0:
            a //= 2
            if m % 8 in (3, 5):
                result = -result
        a, m = m, a
        if a % 4 == 3 and m % 4 == 3:
            result = -result
        a %= m
    return result if m == 1 else 0


def primes_upto(n: int) -> np.ndarray:
    sieve = np.ones(n + 1, dtype=bool)
    sieve[:2] = False
    for p in range(2, int(n ** 0.5) + 1):
        if sieve[p]:
            sieve[p * p :: p] = False
    return np.nonzero(sieve)[0]


def factor(n: int) -> dict[int, int]:
    out: dict[int, int] = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


# --------------------------------------------------------------------------
# Binary quadratic forms and ideals
# --------------------------------------------------------------------------
def reduce_form(a: int, b: int, c: int) -> tuple[int, int, int]:
    """Reduce a positive definite form: |b| <= a <= c, b >= 0 if |b| = a or a = c."""
    D = b * b - 4 * a * c
    while True:
        if b > a or b <= -a:
            nb = b % (2 * a)
            if nb > a:
                nb -= 2 * a
            b = nb
            c = (b * b - D) // (4 * a)
        if a > c:
            a, b, c = c, -b, a
            continue
        if a == c and b < 0:
            b = -b
        return a, b, c


def reduced_forms(D: int) -> list[tuple[int, int, int]]:
    """All reduced primitive forms of discriminant D < 0."""
    d = -D
    forms = []
    a = 1
    while 3 * a * a <= d:
        for b in range(-a + 1, a + 1):
            if (b * b - D) % (4 * a):
                continue
            c = (b * b - D) // (4 * a)
            if c < a:
                continue
            if (a == c) and b < 0:
                continue
            if math.gcd(math.gcd(a, abs(b)), c) != 1:
                continue
            forms.append((a, b, c))
        a += 1
    return forms


def _hnf2(vectors: list[tuple[int, int]]) -> tuple[tuple[int, int], tuple[int, int]]:
    """Hermite normal form of a rank-2 sublattice of Z^2 spanned by vectors.

    Returns basis ((U, 0), (W, V)) with V > 0, U > 0, 0 <= W < U.
    """
    # gcd on second coordinates
    vs = [list(v) for v in vectors]
    # Euclid on second coordinate to get one vector with second coord = g
    rows = [r for r in vs]
    while True:
        nz = [r for r in rows if r[1] != 0]
        if len(nz) <= 1:
            break
        nz.sort(key=lambda r: abs(r[1]))
        piv = nz[0]
        new_rows = [piv]
        for r in rows:
            if r is piv:
                continue
            if r[1] != 0:
                q = r[1] // piv[1]
                r = [r[0] - q * piv[0], r[1] - q * piv[1]]
            new_rows.append(r)
        rows = new_rows
    piv = [r for r in rows if r[1] != 0][0]
    if piv[1] < 0:
        piv = [-piv[0], -piv[1]]
    U = 0
    for r in rows:
        if r[1] == 0:
            U = math.gcd(U, r[0])
    W = piv[0] % U
    return (U, 0), (W, piv[1])


class ImagQuadField:
    """K = Q(sqrt(D)), D < -4 fundamental.  Elements (u + v sqrt(D))/2 stored as (u, v)."""

    def __init__(self, D: int):
        assert D < -4 and is_fundamental(D), D
        self.D = D
        self.d = -D
        self.forms = reduced_forms(D)
        self.h = len(self.forms)
        self.index = {f: i for i, f in enumerate(self.forms)}
        self.identity = self.index[reduce_form(*self.principal_form())]
        self._mult = None

    # ---- forms <-> ideals ----
    def principal_form(self):
        D = self.D
        b = D % 2
        return (1, b, (b * b - D) // 4)

    def form_to_lattice(self, f):
        a, b, _ = f
        # ideal aZ + ((-b + sqrt D)/2)Z ; coordinates (u, v) of 2*alpha
        return [(2 * a, 0), (-b, 1)]

    def lattice_to_form(self, U: int, W: int, V: int):
        """Primitive part of the ideal with HNF basis (U,0),(W,V)."""
        assert U % V == 0 and W % V == 0, (U, W, V)
        a = U // (2 * V)
        b = (-(W // V)) % (2 * a)
        if b > a:
            b -= 2 * a
        D = self.D
        assert (b * b - D) % (4 * a) == 0
        return (a, b, (b * b - D) // (4 * a)), V

    def mul_elems(self, x, y):
        (u1, v1), (u2, v2) = x, y
        D = self.D
        # ((u1 + v1 s)/2)((u2 + v2 s)/2) = (u1u2 + v1v2 D + (u1v2+u2v1) s)/4
        U = u1 * u2 + v1 * v2 * D
        V = u1 * v2 + u2 * v1
        assert U % 2 == 0 and V % 2 == 0
        return (U // 2, V // 2)

    def ideal_product(self, f1, f2):
        """Primitive part and content of the product of the ideals of f1, f2."""
        L1 = self.form_to_lattice(f1)
        L2 = self.form_to_lattice(f2)
        gens = [self.mul_elems(x, y) for x in L1 for y in L2]
        (U, _), (W, V) = _hnf2(gens)
        return self.lattice_to_form(U, W, V)

    def compose(self, i: int, j: int) -> int:
        f, _ = self.ideal_product(self.forms[i], self.forms[j])
        return self.index[reduce_form(*f)]

    def inverse(self, i: int) -> int:
        a, b, c = self.forms[i]
        return self.index[reduce_form(a, -b, c)]

    @property
    def mult(self) -> np.ndarray:
        if self._mult is None:
            h = self.h
            M = np.empty((h, h), dtype=np.int64)
            for i in range(h):
                for j in range(i, h):
                    k = self.compose(i, j)
                    M[i, j] = M[j, i] = k
            self._mult = M
        return self._mult

    # ---- primitive ideals of a given norm ----
    def primitive_ideals_of_norm(self, n: int):
        """Forms (n, b, c), b mod 2n, b^2 = D mod 4n: the primitive ideals of norm n."""
        D = self.D
        out = []
        for b in range(-n + 1, n + 1):
            if (b * b - D) % (4 * n) == 0:
                out.append((n, b, (b * b - D) // (4 * n)))
        return out

    def class_of(self, f) -> int:
        return self.index[reduce_form(*f)]

    # ---- heights ----
    def heights(self) -> np.ndarray:
        d = self.d
        H = np.empty(self.h)
        for i, (a, b, c) in enumerate(self.forms):
            z = complex(-b / (2 * a), math.sqrt(d) / (2 * a))
            H[i] = kronecker_height(z)
        return H

    # ---- characters ----
    def characters(self) -> np.ndarray:
        """Matrix X[k, i] = psi_k(A_i), rows indexed by characters; row 0 trivial."""
        h = self.h
        M = self.mult
        rng = np.random.default_rng(12345)
        coeff = rng.normal(size=h) + 1j * rng.normal(size=h)
        # Operator (T f)(A) = sum_g coeff[g] f(g A)
        T = np.zeros((h, h), dtype=complex)
        for g in range(h):
            for A in range(h):
                T[A, M[g, A]] += coeff[g]
        _, vecs = np.linalg.eig(T)
        chars = []
        e = self.identity
        for k in range(h):
            v = vecs[:, k]
            v = v / v[e]
            # snap to roots of unity of order dividing h
            ang = np.angle(v) * h / (2 * math.pi)
            v = np.exp(2j * math.pi * np.round(ang) / h)
            chars.append(v)
        X = np.array(chars)
        # sanity: homomorphism property and distinctness
        for v in X:
            assert np.allclose(v[M], np.outer(v, v), atol=1e-9)
        assert np.allclose(X @ X.conj().T, h * np.eye(h), atol=1e-6)
        triv = int(np.argmin(np.abs(X - 1).sum(axis=1)))
        order = [triv] + [k for k in range(h) if k != triv]
        return X[order]


# --------------------------------------------------------------------------
# Kronecker height H(z) = -log(Im z |eta(z)|^4)
# --------------------------------------------------------------------------
def kronecker_height(z: complex) -> float:
    y = z.imag
    q = cmath.exp(2j * math.pi * z)
    s = 0.0
    qn = q
    for _ in range(200):
        s += math.log(abs(1 - qn))
        qn *= q
        if abs(qn) < 1e-18:
            break
    # log|eta|^4 = 4(-pi y /12 + sum log|1-q^n|)
    log_eta4 = -math.pi * y / 3 + 4 * s
    return -(math.log(y) + log_eta4)


# --------------------------------------------------------------------------
# Exact L-values for chi_D
# --------------------------------------------------------------------------
@lru_cache(maxsize=None)
def L1_chi(D: int) -> float:
    """L(1, chi_D) for a fundamental discriminant D != 1 (exact finite formulas)."""
    k = abs(D)
    if D < 0:
        s = sum(a * kronecker(D, a) for a in range(1, k))
        return -math.pi * s / k ** 1.5
    s = sum(kronecker(D, a) * math.log(2 * math.sin(math.pi * a / k)) for a in range(1, k))
    return -s / math.sqrt(k)


@lru_cache(maxsize=None)
def logderiv_L1(D: int) -> float:
    """L'/L(1, chi_D) for D < -4 fundamental, via Lerch's formula and the functional equation.

    L(s,chi) = d^{-s} sum_a chi(a) zeta(s, a/d);  zeta'(0, x) = log Gamma(x) - log(2 pi)/2.
    Lambda(s) = (d/pi)^{(s+1)/2} Gamma((s+1)/2) L(s, chi) = Lambda(1 - s) (odd real chi).
    """
    d = -D
    chis = [kronecker(D, a) for a in range(d)]
    L0 = sum(chis[a] * (0.5 - a / d) for a in range(1, d))
    dL0 = -math.log(d) * L0 + sum(chis[a] * math.lgamma(a / d) for a in range(1, d))
    # digamma(1/2) = -gamma - 2 log 2, digamma(1) = -gamma
    return -math.log(d / math.pi) + EULER_GAMMA + math.log(2) - dL0 / L0


def L_at(D: int, s: float, nmax: int = 200000) -> float:
    """L(s, chi_D) for real s >= 2 by direct summation (tail < nmax^{1-s})."""
    return sum(kronecker(D, n) / n ** s for n in range(1, nmax))


def fundamental_discriminants(lo: int, hi: int):
    """Negative fundamental discriminants D = -d with lo <= d <= hi."""
    return [-d for d in range(max(lo, 5), hi + 1) if is_fundamental(-d)]
