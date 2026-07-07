"""Validate the standard library braid words by independent invariants
(determinant, component count, crossing-span) -- per the guide's instruction to
verify rather than trust tabulated data (guide section 10.2)."""

from __future__ import annotations

import sympy as sp

from knots.algebra.laurent import t
from knots.diagrams.braid import BraidWord
from knots.invariants.jones import determinant, jones
from knots.library import braid, get, links, torus_2_n


def _jones_span(b) -> sp.Rational:
    """Breadth of the Jones polynomial = max degree - min degree."""
    expr = sp.expand(jones(b, variable="t").expr)
    poly = sp.Poly(expr * t ** 8, t)  # shift so all exponents are >= 0
    degs = [m[0] for m in poly.monoms()]
    return max(degs) - min(degs)


def test_knot_determinants_and_components():
    expected = {
        "3_1": (1, 3),
        "4_1": (1, 5),
        "5_1": (1, 5),
        "5_2": (1, 7),
        "6_1": (1, 9),
        "6_2": (1, 11),
        "6_3": (1, 13),
    }
    for name, (comp, det) in expected.items():
        b = braid(name)
        assert b.closure_n_components() == comp, name
        assert determinant(b) == det, name


def test_six_crossing_knots_are_alternating_span():
    # alternating knot => Jones span == crossing number; identifies 6_1/6_2/6_3.
    assert _jones_span(braid("6_1")) == 6
    assert _jones_span(braid("6_2")) == 6
    assert _jones_span(braid("6_3")) == 6


def test_torus_family():
    # (2, n) torus: n odd -> knot, even -> 2-comp link; determinant = n.
    assert torus_2_n(3).closure_n_components() == 1
    assert torus_2_n(4).closure_n_components() == 2
    assert determinant(torus_2_n(5)) == 5
    assert determinant(torus_2_n(7)) == 7


def test_links():
    assert links.hopf().closure_n_components() == 2
    assert links.borromean().closure_n_components() == 3
    assert links.whitehead().closure_n_components() == 2
    assert links.solomon().closure_n_components() == 2


def test_lookup_aliases():
    assert get("trefoil").name == "3_1"
    assert get("figure_8").name == "4_1"
    assert get("fig8").name == "4_1"
