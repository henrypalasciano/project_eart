"""Phase 8 acceptance tests: Kauffman F (Dubrovnik) polynomial (guide section 6.5)."""

from __future__ import annotations

from knots.algebra import laurent
from knots.algebra.laurent import LaurentPoly
from knots.diagrams.braid import BraidWord
from knots.invariants.kauffman_f import kauffman_f, kauffman_lambda
from knots.library import braid
from knots.library.values import reference

a, z = laurent.a, laurent.z


def KF(s: str) -> LaurentPoly:
    return LaurentPoly(laurent.sympify_poly(s), (a, z))


def _mirror(F: LaurentPoly) -> LaurentPoly:
    # Dubrovnik mirror relation: F_{K*}(a, z) = F_K(a**-1, -z)
    return LaurentPoly(F.expr.subs({a: 1 / a, z: -z}), (a, z)).canonical()


# --------------------------------------------------------------------------
# base values
# --------------------------------------------------------------------------
def test_unknot_and_unlink():
    assert kauffman_f(braid("unknot")) == KF("1")
    mu = KF("(a - 1/a)/z + 1")
    assert kauffman_f(BraidWord(2, ())) == mu  # 2-component unlink -> mu


def test_reference_values():
    assert kauffman_f(braid("3_1")) == KF(reference("3_1", "kauffman_f"))
    assert kauffman_f(braid("4_1")) == KF(reference("4_1", "kauffman_f"))


# --------------------------------------------------------------------------
# invariance (the real proof of correctness)
# --------------------------------------------------------------------------
def test_reidemeister_III():
    # braid relation sigma1 sigma2 sigma1 = sigma2 sigma1 sigma2 (an R3 move)
    assert kauffman_lambda(BraidWord(3, (1, 2, 1))) == kauffman_lambda(BraidWord(3, (2, 1, 2)))


def test_conjugation_invariance():
    # Markov move I: cyclic rotation of the braid word (regular isotopy)
    b = BraidWord(3, (1, -2, 1, -2))
    bc = BraidWord(3, (-2, 1, -2, 1))
    assert kauffman_lambda(b) == kauffman_lambda(bc)


def test_markov_stabilization():
    # trefoil = closure(sigma_1^3, B_2) = closure(sigma_1^3 sigma_2, B_3)
    assert kauffman_f(BraidWord(2, (1, 1, 1))) == kauffman_f(BraidWord(3, (1, 1, 1, 2)))


def test_amphichirality_of_figure_eight():
    # 4_1 is amphichiral: F(4_1) == F(mirror 4_1), and F is (a->1/a, z->-z) symmetric
    F4 = kauffman_f(braid("4_1"))
    assert F4 == kauffman_f(braid("4_1").mirror_word())
    assert F4 == _mirror(F4)


def test_mirror_relation_trefoil():
    F = kauffman_f(braid("3_1"))
    assert kauffman_f(braid("3_1_left")) == _mirror(F)
