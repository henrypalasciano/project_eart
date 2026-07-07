"""Phase 5 acceptance tests: HOMFLY-PT (guide sections 6.2, 10.2, Appendix A)."""

from __future__ import annotations

import sympy as sp

from knots.algebra import laurent
from knots.algebra.laurent import LaurentPoly
from knots.invariants.homfly import alexander, homfly, homfly_via_webs
from knots.library import braid, torus_2_n
from knots.library.values import reference
from knots.skein.homfly_skein import homfly_skein
from knots.skein.moy import web_walkthrough

a, z, t = laurent.a, laurent.z, laurent.t


def H(name: str) -> LaurentPoly:
    return LaurentPoly(laurent.sympify_poly(reference(name, "homfly")), (a, z))


# --------------------------------------------------------------------------
# reference values (anchored: trefoil 6.2.3, Hopf Appendix A, figure-8)
# --------------------------------------------------------------------------
def test_unknot():
    assert homfly(braid("unknot")) == LaurentPoly(sp.Integer(1), ())


def test_trefoil():
    assert homfly(braid("3_1")) == H("3_1")
    assert homfly(braid("3_1"), method="webs") == H("3_1")


def test_figure_eight():
    assert homfly(braid("4_1")) == H("4_1")


def test_hopf():
    assert homfly(braid("hopf+")) == H("hopf+")
    assert homfly(braid("hopf+"), method="webs") == H("hopf+")
    assert homfly(braid("hopf-")) == H("hopf-")


def test_unlink_2():
    assert homfly(braid("unlink_2")) == H("unlink_2")


# --------------------------------------------------------------------------
# the MOY-web trefoil walkthrough reproduces section 6.2.3
# --------------------------------------------------------------------------
def test_trefoil_walkthrough_intermediates():
    wt = web_walkthrough(braid("3_1"))
    from knots.algebra.quantum import universal_quantum_int

    N = universal_quantum_int()
    q = laurent.q
    # <K> = q^3 [N]^2 + (1 - q^2 - q^-2) [N][N-1]
    Nm1 = LaurentPoly(q * N.expr - a, (q, a))
    expect_bracket = (
        LaurentPoly(q**3, (q,)) * N * N
        + LaurentPoly(1 - q**2 - 1 / q**2, (q,)) * N * Nm1
    )
    assert wt["bracket_qa"] == expect_bracket
    # normalized = 2a - a^-1 + a z^2  (in (q,a) it equals this after qa_to_az)
    assert wt["homfly_az"] == H("3_1")


# --------------------------------------------------------------------------
# web vs skein cross-validation (genuinely independent algorithms)
# --------------------------------------------------------------------------
def test_web_skein_agreement_torus():
    for n in (2, 3, 4, 5, 6, 7):
        b = torus_2_n(n)
        assert homfly_via_webs(b) == homfly_skein(b), n


def test_web_falls_back_for_three_braids():
    # auto method must still produce the right answer for 3-braid knots
    assert homfly(braid("5_2")) == homfly_skein(braid("5_2"))
    assert homfly(braid("6_2")) == homfly_skein(braid("6_2"))


# --------------------------------------------------------------------------
# structural properties
# --------------------------------------------------------------------------
def test_mirror_property():
    # General HOMFLY mirror relation: P_{K*}(a, z) = P_K(a**-1, -z).
    # (For knots the z->-z is invisible; for even-component links it is the
    #  sign that distinguishes hopf+ from hopf-.)
    for name in ("3_1", "4_1", "5_2", "hopf+"):
        P = homfly(braid(name))
        mir = LaurentPoly(P.expr.subs({a: 1 / a, z: -z}), (a, z)).canonical()
        Kstar = homfly(braid(name).mirror_word())
        assert Kstar == mir, name


def test_alexander_identifies_6_1():
    # Stevedore knot 6_1: Alexander = 2t^2 - 5t + 2 up to units; Conway-normalized
    # (Delta(1) = 1) this is 5 - 2t - 2/t.
    d = alexander(braid("6_1"))
    assert d == LaurentPoly(5 - 2 * t - 2 / t, (t,))
    assert d.expr.subs(t, 1) == 1


def test_conway_trefoil():
    # Conway nabla(3_1) = z^2 + 1
    from knots.invariants.homfly import conway

    assert conway(braid("3_1")) == LaurentPoly(z**2 + 1, (z,))
