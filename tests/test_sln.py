"""Phase 6 acceptance tests: sl(N) polynomial, two routes (guide section 6.3)."""

from __future__ import annotations

import sympy as sp

from knots.algebra import laurent
from knots.algebra.laurent import LaurentPoly
from knots.algebra.quantum import quantum_int
from knots.invariants.jones import jones
from knots.invariants.sl_n import sl_n_via_homfly, sl_n_via_rmatrix
from knots.library import braid
from knots.library.values import reference
from knots.rmatrix.braid_action import r_inverse_holds, yang_baxter_holds
from knots.rmatrix.sl_n import quantum_trace_of_braid
from knots.diagrams.braid import BraidWord

q, t = laurent.q, laurent.t


def Q(s: str) -> LaurentPoly:
    return LaurentPoly(laurent.sympify_poly(s), (q,))


# --------------------------------------------------------------------------
# R-matrix sanity (guide section 6.3 tests)
# --------------------------------------------------------------------------
def test_r_matrix_inverse():
    assert all(r_inverse_holds(N) for N in (2, 3, 4))


def test_yang_baxter():
    assert all(yang_baxter_holds(N) for N in (2, 3))


def test_quantum_dimension():
    for N in (2, 3, 4):
        qd = quantum_trace_of_braid(BraidWord(1, ()), N)
        assert LaurentPoly(qd, (q,)) == quantum_int(N)


# --------------------------------------------------------------------------
# reference values (guide section 3.4)
# --------------------------------------------------------------------------
def test_trefoil_sl2_sl3():
    assert sl_n_via_homfly(braid("3_1"), 2) == Q(reference("3_1", "sl2"))
    assert sl_n_via_homfly(braid("3_1"), 3) == Q(reference("3_1", "sl3"))


def test_trefoil_sl4():
    assert sl_n_via_homfly(braid("3_1"), 4) == Q("-q**-16 + q**-10 + q**-6")


def test_unknot_normalizations():
    assert sl_n_via_homfly(braid("unknot"), 3) == LaurentPoly(sp.Integer(1), ())
    assert sl_n_via_homfly(braid("unknot"), 3, normalized=False) == quantum_int(3)


# --------------------------------------------------------------------------
# Route A vs Route B (independent algorithms must agree)
# --------------------------------------------------------------------------
def test_routes_agree():
    for name in ("3_1", "3_1_left", "4_1", "5_1", "5_2", "6_1", "6_2", "6_3"):
        b = braid(name)
        for N in (2, 3, 4):
            assert sl_n_via_homfly(b, N) == sl_n_via_rmatrix(b, N), (name, N)


# --------------------------------------------------------------------------
# cross-invariant: sl(2) and Jones are related by t = q**-2
# --------------------------------------------------------------------------
def test_sl2_matches_jones():
    for name in ("3_1", "4_1", "5_1", "5_2", "6_2"):
        v = jones(braid(name), variable="t").expr.subs(t, q ** (-2))
        x2 = sl_n_via_homfly(braid(name), 2)
        assert LaurentPoly(v, (q,)) == x2, name


# --------------------------------------------------------------------------
# numerical sanity (guide Appendix B.9): both routes agree at q = 1.5
# --------------------------------------------------------------------------
def test_numerical_sanity():
    for name in ("5_2", "6_2"):
        b = braid(name)
        a_val = complex(sl_n_via_homfly(b, 3).expr.subs(q, sp.Rational(3, 2)))
        b_val = complex(sl_n_via_rmatrix(b, 3).expr.subs(q, sp.Rational(3, 2)))
        assert abs(a_val - b_val) < 1e-9
