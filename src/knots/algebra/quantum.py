"""Quantum integers, factorials, and binomials (guide section 3.1, 5.2).

Conventions::

    [n]_q   = (q**n - q**-n) / (q - q**-1)            (quantum integer)
    [n]_q!  = [1]_q [2]_q ... [n]_q                    (quantum factorial)
    [N k]_q = [N]_q! / ([k]_q! [N-k]_q!)               (quantum binomial)

so ``[1] = 1``, ``[2] = q + q**-1``, ``[3] = q**2 + 1 + q**-2``,
``[4] = q**3 + q + q**-1 + q**-3``.

For HOMFLY the integer ``N`` is symbolic and ``[N]`` is replaced by the
"universal" quantum integer ``(a - a**-1) / (q - q**-1)`` (with ``a = q**N``).
"""

from __future__ import annotations

import sympy as sp

from knots.algebra import laurent
from knots.algebra.laurent import LaurentPoly


def quantum_int(n: int, q: sp.Symbol = laurent.q) -> LaurentPoly:
    """``[n]_q``.

    For ``n >= 0`` this expands as ``q**(n-1) + q**(n-3) + ... + q**-(n-1)``.
    For ``n < 0``, ``[n]_q = -[-n]_q``.  ``[0]_q = 0``.
    """
    if n < 0:
        return -quantum_int(-n, q)
    if n == 0:
        return LaurentPoly.constant(0, symbols=(q,))
    terms = sum(q ** (n - 1 - 2 * k) for k in range(n))
    return LaurentPoly(sp.expand(terms), (q,))


def quantum_factorial(n: int, q: sp.Symbol = laurent.q) -> LaurentPoly:
    """``[n]_q! = [1]_q [2]_q ... [n]_q`` (with ``[0]_q! = 1``)."""
    if n < 0:
        raise ValueError("quantum factorial requires n >= 0")
    out = LaurentPoly.one((q,))
    for k in range(1, n + 1):
        out = out * quantum_int(k, q)
    return out.canonical()


def quantum_binomial(N: int, k: int, q: sp.Symbol = laurent.q) -> LaurentPoly:
    """``[N choose k]_q = [N]_q! / ([k]_q! [N-k]_q!)``.

    Returns ``0`` for ``k < 0`` or ``k > N``.
    """
    if k < 0 or k > N:
        return LaurentPoly.constant(0, symbols=(q,))
    num = quantum_factorial(N, q)
    den = quantum_factorial(k, q) * quantum_factorial(N - k, q)
    return (num / den).canonical()


def universal_quantum_int(
    q: sp.Symbol = laurent.q,
    a: sp.Symbol = laurent.a,
) -> LaurentPoly:
    """The "universal" ``[N]`` for HOMFLY: ``(a - a**-1) / (q - q**-1)``.

    Here ``a`` plays the role of ``q**N``; specializing ``a -> q**N`` recovers
    the ordinary ``[N]_q``.
    """
    return LaurentPoly((a - 1 / a) / (q - 1 / q), (q, a))
