"""The colored Jones polynomial ``J_n`` via cabling and Jones-Wenzl projectors
(guide section 6.4).

For a knot ``K`` presented as the closure of a braid ``beta in B_k``:

  1. cable: replace each strand by ``m = n-1`` parallel strands -> ``beta^(m) in
     B_{mk}`` (each generator becomes a block crossing);
  2. map the cabled braid into ``TL_{mk}`` via the Kauffman bracket
     ``sigma_i -> A . 1 + A^-1 . e_i`` (and the inverse for negative crossings);
  3. decorate every group of ``m`` strands with the Jones-Wenzl projector
     ``f_m`` and take the Markov trace (close the ``mk`` strands);
  4. correct the framing introduced by cabling and substitute ``A**2 = q`` to
     obtain a polynomial in ``q`` with ``J_n(unknot) = [n]_q``.

The framing/normalization constants are calibrated against ``J_n(unknot) = [n]_q``
and the cross-checks ``J_2 = V`` (normalized) and ``J_3(3_1)`` (published); see
the test suite.
"""

from __future__ import annotations

import sympy as sp

from knots.algebra import laurent
from knots.algebra.laurent import LaurentPoly
from knots.algebra.quantum import quantum_int
from knots.diagrams.braid import BraidWord
from knots.diagrams import to_pd  # noqa: F401  (kept for API symmetry)
from knots.projectors.jones_wenzl import jones_wenzl
from knots.projectors.temperley_lieb import DELTA, DELTA_IN_A, TLElement

A = laurent.A
q = laurent.q


# ---------------------------------------------------------------------------
# cabling
# ---------------------------------------------------------------------------
def _block_swap_word(m: int) -> list[int]:
    """Positive braid word (1-indexed generators in ``B_{2m}``) swapping two
    adjacent blocks of ``m`` strands."""
    return [m - i + j for i in range(m) for j in range(m)]


def cable_braid(braid: BraidWord, m: int) -> BraidWord:
    """The ``m``-cable of a braid: each generator becomes a block crossing."""
    base = _block_swap_word(m)
    word: list[int] = []
    for g in braid.word:
        offset = (abs(g) - 1) * m
        sign = 1 if g > 0 else -1
        word += [sign * (offset + idx) for idx in base]
    return BraidWord(braid.n_strands * m, tuple(word))


# ---------------------------------------------------------------------------
# Kauffman bracket representation of B_d in TL_d
# ---------------------------------------------------------------------------
def _bracket_generator(d: int, g: int) -> TLElement:
    i = abs(g) - 1
    ident = TLElement.identity(d)
    e = TLElement.generator(d, i)
    if g > 0:
        return ident.scale(A) + e.scale(1 / A)
    return ident.scale(1 / A) + e.scale(A)


def _bracket_rep(braid: BraidWord) -> TLElement:
    d = braid.n_strands
    rho = TLElement.identity(d)
    for g in braid.word:
        rho = rho * _bracket_generator(d, g)
    return rho


def _embed_at(elt: TLElement, d: int, off: int) -> TLElement:
    """Embed a ``TL_m`` element on strands ``[off, off+m)`` of ``TL_d``."""
    m = elt.d
    out: dict = {}
    for diag, coeff in elt.coeffs.items():
        arcs = set()
        for arc in diag:
            x, y = tuple(arc)

            def mp(p: int) -> int:
                return off + p if p < m else d + off + (p - m)

            arcs.add(frozenset((mp(x), mp(y))))
        for j in range(d):
            if not (off <= j < off + m):
                arcs.add(frozenset((j, j + d)))
        out[frozenset(arcs)] = coeff
    return TLElement(d, out)


def _projector_decoration(k: int, m: int) -> TLElement:
    """``f_m`` placed on each of the ``k`` groups of ``m`` strands in ``TL_{mk}``."""
    d = m * k
    P = TLElement.identity(d)
    f = jones_wenzl(m)
    for group in range(k):
        P = P * _embed_at(f, d, group * m)
    return P


# ---------------------------------------------------------------------------
# colored Jones
# ---------------------------------------------------------------------------
def _raw_bracket_A(braid: BraidWord, m: int) -> sp.Expr:
    """The Markov trace of the projector-decorated ``m``-cable, in ``A``."""
    if m == 0:
        return sp.Integer(1)
    cabled = cable_braid(braid, m)
    P = _projector_decoration(braid.n_strands, m)
    rho = _bracket_rep(cabled)
    T = P * rho * P
    # closure value is a rational function in (A, delta_); substitute the loop
    # symbol delta_ = -A**2 - A**-2 to obtain an expression in A alone.
    return sp.expand(T.closure_value().subs(DELTA, DELTA_IN_A))


def colored_jones(diagram, n: int, *, normalized: bool = False) -> LaurentPoly:
    """The ``n``-colored Jones polynomial ``J_n(K; q)``.

    With ``normalized=False`` the unknot evaluates to ``[n]_q``; with
    ``normalized=True`` it evaluates to ``1`` (then ``J_2 = V``, the ordinary
    Jones polynomial in the ``sl(2)`` ``q``-variable).
    """
    if isinstance(diagram, str):
        diagram = BraidWord.parse(diagram)
    if not isinstance(diagram, BraidWord):
        raise TypeError("colored_jones currently requires a BraidWord")
    if n < 1:
        raise ValueError("color n must be >= 1")
    m = n - 1
    if m == 0:  # trivial representation
        return LaurentPoly(sp.Integer(1), ())

    raw = _raw_bracket_A(diagram, m)
    w = diagram.writhe()
    # framing: a positive curl on an f_m strand contributes (-1)^m A^(m^2+2m);
    # remove the writhe-induced framing of the cable.
    twist = (-1) ** m * A ** (m**2 + 2 * m)
    framed = sp.expand(raw * twist ** (-w))
    # the closure carries an overall (-1)^m sign and m^2... resolved by A^2 = q
    value_A = sp.expand(((-1) ** m) * framed)
    value_q = value_A.subs(A, sp.sqrt(q))
    result = LaurentPoly(value_q, (q,)).canonical()
    if normalized:
        result = (result / quantum_int(n)).canonical()
    return result
