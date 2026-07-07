"""Phase 4 acceptance tests: webs and MOY reductions (guide section 5.7, Phase 4).

Hand-computed closed webs evaluate to the correct universal quantum binomials:
single 1-circle -> [N], 2-circle -> [N choose 2], theta(1,1,2) -> [N][N-1],
two disjoint 1-circles -> [N]**2.
"""

from __future__ import annotations

from knots.algebra import laurent
from knots.algebra.laurent import LaurentPoly
from knots.algebra.quantum import universal_quantum_int
from knots.diagrams.braid import BraidWord
from knots.library import braid
from knots.webs.reductions import evaluate_web
from knots.webs.web import Web, build_state_web

q, a = laurent.q, laurent.a


def N() -> LaurentPoly:
    return universal_quantum_int()


def Nm1() -> LaurentPoly:
    return LaurentPoly(q * N().expr - a, (q, a))  # [N-1] = q[N] - a


def test_single_one_circle():
    web = Web(circles_1=1)
    assert evaluate_web(web) == N()


def test_two_one_circles():
    web = Web(circles_1=2)
    assert evaluate_web(web) == (N() * N()).canonical()


def test_two_circle_binomial():
    web = Web(circles_2=1)
    expect = LaurentPoly(N().expr * Nm1().expr / (q + 1 / q), (q, a))  # [N choose 2]
    assert evaluate_web(web) == expect


def test_theta_graph_is_cl_H():
    # sigma_1 closure, H-resolution -> theta(1,1,2) -> [N][N-1]
    pd = BraidWord.parse("1").to_pd()
    web = build_state_web(pd, ("H",))
    assert evaluate_web(web) == (N() * Nm1()).canonical()


def test_sigma1_all_I_two_circles():
    pd = BraidWord.parse("1").to_pd()
    web = build_state_web(pd, ("I",))
    assert evaluate_web(web) == (N() * N()).canonical()


def test_trefoil_all_states_grouped():
    # cl(I)=[N]**2 ; cl(H)=cl(H^2-style)... check the all-I and all-H states.
    pd = braid("3_1").to_pd()
    all_I = evaluate_web(build_state_web(pd, ("I", "I", "I")))
    assert all_I == (N() * N()).canonical()
    # all-H of sigma_1^3: H^3 = [2]^2 H, closed -> [2]^2 [N][N-1]
    all_H = evaluate_web(build_state_web(pd, ("H", "H", "H")))
    q2 = LaurentPoly(q + 1 / q, (q,))
    assert all_H == (q2 * q2 * N() * Nm1()).canonical()
