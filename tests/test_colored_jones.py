"""Phase 7 acceptance tests: colored Jones via Jones-Wenzl (guide section 6.4)."""

from __future__ import annotations

import sympy as sp

from knots.algebra import laurent
from knots.algebra.laurent import LaurentPoly
from knots.algebra.quantum import quantum_int
from knots.diagrams.braid import BraidWord
from knots.invariants.colored_jones import cable_braid, colored_jones
from knots.invariants.sl_n import sl_n_via_homfly
from knots.library import braid
from knots.library.values import reference
from knots.projectors.jones_wenzl import chebyshev_delta, jones_wenzl
from knots.projectors.temperley_lieb import DELTA, TLElement

q = laurent.q


def _tl_is_zero(elt: TLElement) -> bool:
    return all(sp.cancel(c) == 0 for c in elt.coeffs.values())


# --------------------------------------------------------------------------
# Temperley-Lieb algebra
# --------------------------------------------------------------------------
def test_tl_generator_relation():
    # e_i^2 = delta e_i
    for d in (2, 3, 4):
        for i in range(d - 1):
            e = TLElement.generator(d, i)
            assert _tl_is_zero(e * e - e.scale(DELTA))


def test_tl_identity():
    d = 3
    e = TLElement.generator(d, 1)
    assert _tl_is_zero(TLElement.identity(d) * e - e)


# --------------------------------------------------------------------------
# Jones-Wenzl projectors
# --------------------------------------------------------------------------
def test_jw_idempotent():
    for n in (2, 3, 4):
        f = jones_wenzl(n)
        assert _tl_is_zero(f * f - f)


def test_jw_kills_cups():
    for n in (2, 3, 4):
        f = jones_wenzl(n)
        for i in range(n - 1):
            assert _tl_is_zero(f * TLElement.generator(n, i))


def test_jw_closure_is_chebyshev():
    for n in (1, 2, 3, 4):
        assert sp.simplify(jones_wenzl(n).closure_value() - chebyshev_delta(n)) == 0


# --------------------------------------------------------------------------
# cabling
# --------------------------------------------------------------------------
def test_cable_braid_dimensions():
    b = BraidWord(2, (1, 1, 1))
    cab = cable_braid(b, 2)
    assert cab.n_strands == 4
    # each generator -> m^2 = 4 block crossings
    assert len(cab.word) == len(b.word) * 4


# --------------------------------------------------------------------------
# colored Jones values
# --------------------------------------------------------------------------
def test_unknot_is_quantum_n():
    for n in (2, 3, 4):
        assert colored_jones(braid("unknot"), n) == quantum_int(n)


def test_j2_equals_jones_for_knots():
    # normalized 2-colored Jones == sl(2) polynomial (the ordinary Jones)
    for name in ("3_1", "4_1", "5_1", "5_2", "6_2"):
        assert colored_jones(braid(name), 2, normalized=True) == sl_n_via_homfly(braid(name), 2)


def test_j3_trefoil_reference():
    expect = LaurentPoly(laurent.sympify_poly(reference("3_1", "j3")), (q,))
    assert colored_jones(braid("3_1"), 3) == expect


def test_markov_stabilization_invariance():
    # trefoil = closure(sigma_1^3, B_2) = closure(sigma_1^3 sigma_2^{+/-1}, B_3)
    b2 = BraidWord(2, (1, 1, 1))
    for stab in (BraidWord(3, (1, 1, 1, 2)), BraidWord(3, (1, 1, 1, -2))):
        for n in (2, 3):
            assert colored_jones(b2, n) == colored_jones(stab, n), (stab, n)


def test_mirror_and_amphichiral():
    # J_n(K*)(q) = J_n(K)(1/q)
    j3r = colored_jones(braid("3_1"), 3)
    j3l = colored_jones(braid("3_1_left"), 3)
    assert j3l == LaurentPoly(j3r.expr.subs(q, 1 / q), (q,)).canonical()
    # figure-eight is amphichiral -> J_3 invariant under q -> 1/q
    j3f = colored_jones(braid("4_1"), 3)
    assert j3f == LaurentPoly(j3f.expr.subs(q, 1 / q), (q,)).canonical()
