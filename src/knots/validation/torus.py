"""Independent literature check for the colored Jones polynomial: the
Rosso-Jones formula for ``(2, 2p+1)`` torus knots, in the q-hypergeometric
form of Habiro / Hikami (arXiv:math-ph/0407043, eq. for ``J_{T(2,2p+1)}(N)``):

    J_{T(2,2p+1)}(N) = q^{p(1-N^2)} *
        sum_{s_p >= ... >= s_1 >= 0}  q^{(p-1) s_p (s_p+1)}
            * (q^{1-N}; q)_{s_p} (q^{1+N}; q)_{s_p} / (q; q)_{s_p}
            * prod_{i=1}^{p-1} q^{s_i^2 - (2 s_p + 1) s_i} gbinom(s_{i+1}, s_i)

with ``(x; q)_s`` the q-Pochhammer symbol and ``gbinom`` the Gaussian binomial
``(q)_n / ((q)_k (q)_{n-k})``.  The sum is finite: ``(q^{1-N}; q)_{s} = 0`` for
``s >= N``.  The formula is normalized to ``J(unknot) = 1``.

Convention map to this library (calibrated at ``N = 2`` against the
KnotInfo-validated Jones polynomial, then parameter-free at higher ``N``):
the formula's knot is the *left-handed* ``T(2,2p+1)`` with its ``q`` equal to
the Jones variable ``t`` (at ``N=2`` it reproduces ``V(3_1_left)(t)``), while
our ``torus_2_n(2p+1)`` (closure of ``sigma_1**(2p+1)``) is right-handed with
``t = q**-2``.  Mirroring is ``t -> t**-1``, so

    colored_jones(torus_2_n(2p+1), n, normalized=True)  ==  J(N=n) at q -> q**2.
"""

from __future__ import annotations

import itertools
from functools import lru_cache

import sympy as sp

from knots.algebra import laurent
from knots.algebra.laurent import LaurentPoly

_q = laurent.q


def _pochhammer(x: sp.Expr, s: int) -> sp.Expr:
    """``(x; q)_s = prod_{j=0}^{s-1} (1 - x q^j)``."""
    out = sp.Integer(1)
    for j in range(s):
        out *= 1 - x * _q**j
    return sp.expand(out)


@lru_cache(maxsize=None)
def _qfac(n: int) -> sp.Expr:
    """``(q; q)_n``."""
    return _pochhammer(_q, n)


def _gaussian_binomial(n: int, k: int) -> sp.Expr:
    """Gaussian binomial ``(q)_n / ((q)_k (q)_{n-k})``."""
    if k < 0 or k > n:
        return sp.Integer(0)
    return sp.cancel(_qfac(n) / (_qfac(k) * _qfac(n - k)))


def hikami_torus_colored_jones(p: int, N: int) -> sp.Expr:
    """``J_{T(2,2p+1)}(N)`` by the Rosso-Jones / Habiro-Hikami sum above,
    normalized to ``J(unknot) = 1``, as a sympy expression in ``q``."""
    if p < 1 or N < 1:
        raise ValueError("need p >= 1 and N >= 1")
    total = sp.Integer(0)
    # s_p ranges over 0..N-1 (the Pochhammer kills s_p >= N);
    # s_1 <= s_2 <= ... <= s_p.
    for s_p in range(N):
        head = (
            _q ** ((p - 1) * s_p * (s_p + 1))
            * _pochhammer(_q ** (1 - N), s_p)
            * _pochhammer(_q ** (1 + N), s_p)
            / _qfac(s_p)
        )
        if p == 1:
            total += head
            continue
        for lower in itertools.product(range(s_p + 1), repeat=p - 1):
            s = list(lower)  # s_1 .. s_{p-1}
            if any(s[i] > s[i + 1] for i in range(len(s) - 1)):
                continue
            chain = [*s, s_p]  # s_1 .. s_p
            term = sp.Integer(1)
            for i in range(1, p):  # i = 1 .. p-1 (1-indexed as in the formula)
                s_i, s_next = chain[i - 1], chain[i]
                term *= _q ** (s_i**2 - (2 * s_p + 1) * s_i) * _gaussian_binomial(
                    s_next, s_i
                )
            total += head * term
    total = sp.cancel(_q ** (p * (1 - N * N)) * total)
    return sp.expand(total)


def rosso_jones_prediction(p: int, n: int, *, normalized: bool = True) -> LaurentPoly:
    """The literature value of our ``colored_jones(torus_2_n(2p+1), n)``:
    the Hikami sum mapped by ``q -> q**2`` (mirror + variable convention)."""
    expr = hikami_torus_colored_jones(p, n).subs(_q, _q**2)
    out = LaurentPoly(sp.expand(sp.cancel(expr)), (_q,))
    if not normalized:
        from knots.algebra.quantum import quantum_int

        out = (out * quantum_int(n)).canonical()
    return out.canonical()
