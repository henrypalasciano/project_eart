"""Cross-invariant consistency tests (guide section 3.5, 7.1).

These tie the independent engines together: HOMFLY (web + skein), the Kauffman
bracket (Jones), the sl(N) R-matrix, and the Jones-Wenzl colored Jones must all
agree where the mathematics says they should.  Agreement across genuinely
different algorithms is the strongest correctness evidence available.
"""

from __future__ import annotations

import sympy as sp

from knots.algebra import laurent
from knots.algebra.conversions import homfly_to_jones
from knots.algebra.laurent import LaurentPoly
from knots.invariants.colored_jones import colored_jones
from knots.invariants.homfly import homfly, homfly_skein, homfly_via_webs
from knots.invariants.jones import jones
from knots.invariants.sl_n import sl_n_via_homfly, sl_n_via_rmatrix
from knots.library import braid, torus_2_n

KNOTS = ["3_1", "3_1_left", "4_1", "5_1", "5_2", "6_1", "6_2", "6_3"]
a, z, t = laurent.a, laurent.z, laurent.t


def test_jones_bracket_equals_jones_homfly():
    # Kauffman-bracket Jones == HOMFLY-derived Jones (two independent routes)
    for name in KNOTS:
        b = braid(name)
        assert jones(b) == homfly_to_jones(homfly(b)), name


def test_homfly_web_equals_skein_where_reducible():
    # the (2,n) torus family is web-reducible; both engines must agree
    for n in (2, 3, 4, 5, 6, 7, 8):
        b = torus_2_n(n)
        assert homfly_via_webs(b) == homfly_skein(b), n


def test_sln_routeA_equals_routeB():
    for name in KNOTS:
        b = braid(name)
        for N in (2, 3):
            assert sl_n_via_homfly(b, N) == sl_n_via_rmatrix(b, N), (name, N)


def test_colored_j2_equals_sl2():
    for name in ("3_1", "4_1", "5_1", "5_2"):
        b = braid(name)
        assert colored_jones(b, 2, normalized=True) == sl_n_via_homfly(b, 2), name


def test_homfly_mirror_relation():
    # P_{K*}(a, z) = P_K(a**-1, -z)  (z -> -z matters for even-component links)
    for name in KNOTS + ["hopf+"]:
        b = braid(name)
        P = homfly(b)
        mir = LaurentPoly(P.expr.subs({a: 1 / a, z: -z}), (a, z)).canonical()
        assert homfly(b.mirror_word()) == mir, name


def test_torus_2_5_is_5_1():
    # 5_1 is the (2,5) torus knot; the library braid and torus_2_n(5) agree
    assert homfly(braid("5_1")) == homfly(torus_2_n(5))


def test_numerical_agreement_random_point():
    # last-line numerical sanity (guide Appendix B.9): every route agrees at a
    # generic value
    for name in ("5_2", "6_2"):
        b = braid(name)
        ja = complex(jones(b).expr.subs(t, sp.Rational(7, 5)))
        jb = complex(homfly_to_jones(homfly(b)).expr.subs(t, sp.Rational(7, 5)))
        assert abs(ja - jb) < 1e-9, name
