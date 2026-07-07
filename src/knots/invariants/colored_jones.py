"""The colored Jones polynomial ``J_n`` via cabling and Jones-Wenzl projectors
(guide section 6.4), FLINT-backed.

For a knot ``K`` presented as the closure of a braid ``beta in B_k``:

  1. cable: replace each strand by ``m = n-1`` parallel strands -> ``beta^(m) in
     B_{mk}`` (each generator becomes a block crossing);
  2. map the cabled braid into ``TL_{mk}`` over ``Q(A)`` via the Kauffman
     bracket ``sigma_i -> A . 1 + A**-1 . e_i`` (inverse for negative
     crossings);
  3. decorate every group of ``m`` strands with the Jones-Wenzl projector
     ``f_m`` and take the Markov trace (close the ``mk`` strands).  Because the
     Markov trace satisfies ``tr(P rho P) = tr(P rho)`` (``P`` idempotent), the
     projector is multiplied in **once, first** -- every intermediate product
     then stays in the image of ``P``, which keeps supports small;
  4. correct the framing introduced by cabling and substitute ``A**2 = q`` to
     obtain a polynomial in ``q`` with ``J_n(unknot) = [n]_q``.

The framing/normalization constants are calibrated against ``J_n(unknot) = [n]_q``
and the cross-checks ``J_2 = V`` (normalized) and ``J_3(3_1)`` (published); see
the test suite.
"""

from __future__ import annotations

import sympy as sp

from knots.algebra import laurent
from knots.algebra.fastpoly import QuLaurent, QuRat, quantum_int_qu
from knots.algebra.laurent import LaurentPoly
from knots.diagrams.braid import BraidWord
from knots.diagrams import to_pd  # noqa: F401  (kept for API symmetry)
from knots.projectors.jones_wenzl import jones_wenzl_in_A
from knots.projectors.temperley_lieb import RING_A, TLElement

from flint import fmpq_poly

# A and A**-1 as elements of Q(A)
_A = QuRat(fmpq_poly([0, 1]))
_A_INV = QuRat(fmpq_poly([1]), fmpq_poly([0, 1]))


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
# Kauffman bracket representation of B_d in TL_d over Q(A)
# ---------------------------------------------------------------------------
def _bracket_generator(d: int, g: int) -> TLElement:
    i = abs(g) - 1
    ident = TLElement.identity(d, RING_A)
    e = TLElement.generator(d, i, RING_A)
    if g > 0:
        return ident.scale(_A) + e.scale(_A_INV)
    return ident.scale(_A_INV) + e.scale(_A)


def _embed_at(elt: TLElement, d: int, off: int) -> TLElement:
    """Embed a ``TL_m`` element on strands ``[off, off+m)`` of ``TL_d``."""
    m = elt.d
    out: dict = {}
    for diag, coeff in elt.coeffs.items():
        arr = [-1] * (2 * d)

        def mp(p: int) -> int:
            return off + p if p < m else d + off + (p - m)

        for x in range(2 * m):
            arr[mp(x)] = mp(diag[x])
        for j in range(d):
            if not (off <= j < off + m):
                arr[j], arr[j + d] = j + d, j
        out[tuple(arr)] = coeff
    return TLElement(d, out, elt.ring)


def _projector_decoration(k: int, m: int) -> TLElement:
    """``f_m`` placed on each of the ``k`` groups of ``m`` strands in ``TL_{mk}``."""
    d = m * k
    P = TLElement.identity(d, RING_A)
    f = jones_wenzl_in_A(m)
    for group in range(k):
        P = P * _embed_at(f, d, group * m)
    return P


# ---------------------------------------------------------------------------
# colored Jones
# ---------------------------------------------------------------------------
def _raw_bracket_A(braid: BraidWord, m: int) -> QuRat:
    """The Markov trace of the projector-decorated ``m``-cable, in ``Q(A)``."""
    if m == 0:
        return QuRat.one()
    cabled = cable_braid(braid, m)
    d = cabled.n_strands
    # tr(P rho P) = tr(P rho): multiply the projector in first, then feed the
    # cabled generators one by one -- intermediates stay JW-compressed.
    S = _projector_decoration(braid.n_strands, m)
    for g in cabled.word:
        S = S * _bracket_generator(d, g)
    return S.closure_value()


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
        return LaurentPoly.one()

    raw = _raw_bracket_A(diagram, m).as_laurent()  # Laurent in A, or upstream bug
    w = diagram.writhe()
    # framing: a positive curl on an f_m strand contributes (-1)^m A^(m^2+2m);
    # remove the writhe-induced framing of the cable.  The closure carries an
    # extra overall (-1)^m sign.
    sign = -1 if (m * (w + 1)) % 2 else 1
    value_A = raw * QuLaurent.monomial(-(m * m + 2 * m) * w, sign)
    if normalized:
        value_A = value_A.divexact(_quantum_int_in_A(n))
    # A -> sqrt(q): halve the exponents
    half = sp.Rational(1, 2)
    return LaurentPoly(value_A.to_sympy(laurent.q, exp_scale=half), (laurent.q,)).canonical()


def _quantum_int_in_A(n: int) -> QuLaurent:
    """``[n]_q`` written in ``A`` (``q = A**2``): exponents doubled."""
    qn = quantum_int_qu(n)
    return QuLaurent.from_coeffs(
        [qn.p[i // 2] if i % 2 == 0 else 0 for i in range(2 * qn.p.degree() + 1)],
        2 * qn.off,
    )
