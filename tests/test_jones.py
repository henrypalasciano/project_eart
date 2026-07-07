"""Phase 3 acceptance tests: Jones polynomial (guide sections 6.1, 10.2)."""

from __future__ import annotations

import sympy as sp

from knots.algebra.laurent import LaurentPoly, t
from knots.diagrams.braid import BraidWord
from knots.invariants.jones import determinant, jones
from knots.library import braid
from knots.library.values import reference
from knots.skein.kauffman_bracket import kauffman_bracket


def J(s: str) -> LaurentPoly:
    return LaurentPoly(sp.sympify(s), (t,))


def ref(name: str) -> LaurentPoly:
    return J(reference(name, "jones"))


def test_unknot():
    assert jones(BraidWord(1, ())) == ref("unknot")
    assert kauffman_bracket(BraidWord(1, ())) == LaurentPoly(sp.Integer(1), ())


def test_trefoil_both_chiralities():
    assert jones(braid("3_1")) == ref("3_1")
    assert jones(braid("3_1_left")) == ref("3_1_left")
    # mirror relation V_{K*}(t) = V_K(1/t)
    vr = jones(braid("3_1")).expr
    vl = jones(braid("3_1_left")).expr
    assert sp.simplify(vr.subs(t, 1 / t) - vl) == 0


def test_figure_eight_amphichiral():
    assert jones(braid("4_1")) == ref("4_1")
    v = jones(braid("4_1")).expr
    assert sp.simplify(v.subs(t, 1 / t) - v) == 0  # amphichiral


def test_hopf_links():
    assert jones(braid("hopf+")) == J(reference("hopf+", "jones"))
    assert jones(braid("hopf-")) == J(reference("hopf-", "jones"))


def test_5_1_and_5_2_determinants():
    assert determinant(braid("5_1")) == 5
    assert determinant(braid("5_2")) == 7


def test_unlink_2():
    v = jones(BraidWord(2, ()))
    assert v == J(reference("unlink_2", "jones"))


def test_determinants_small_knots():
    expected = {
        "3_1": 3,
        "4_1": 5,
        "5_1": 5,
        "5_2": 7,
        "6_2": 11,
        "6_3": 13,
    }
    for name, det in expected.items():
        assert determinant(braid(name)) == det, name


def test_jones_orientation_independence_for_knots():
    # Jones of a knot is independent of orientation reversal; reversing all
    # braid strands corresponds to reading the word backwards.
    b = braid("5_2")
    rev = BraidWord(b.n_strands, tuple(reversed(b.word)))
    assert jones(b) == jones(rev)
