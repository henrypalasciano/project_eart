"""Phase 1 acceptance tests: algebra layer (guide sections 5.1, 5.2, 6.2.2)."""

from __future__ import annotations

import sympy as sp

from knots.algebra import laurent
from knots.algebra.conversions import (
    homfly_to_jones,
    homfly_to_sln,
    qa_to_az,
)
from knots.algebra.laurent import LaurentPoly
from knots.algebra.quantum import (
    quantum_binomial,
    quantum_factorial,
    quantum_int,
    universal_quantum_int,
)

q = laurent.q
a = laurent.a
z = laurent.z
t = laurent.t


def L(expr) -> LaurentPoly:
    return LaurentPoly(sp.sympify(expr), tuple(sp.sympify(expr).free_symbols))


# --------------------------------------------------------------------------
# LaurentPoly (section 5.1)
# --------------------------------------------------------------------------
def test_laurent_basic_identities():
    assert L(q) * L(1 / q) == L(1)
    assert (L(q) - L(1 / q)) * (L(q) + L(1 / q)) == L(q**2 - 1 / q**2)
    assert (L(1 / (q - 1 / q))) * L(q - 1 / q) == L(1)


def test_laurent_rational_exponents():
    assert L(q ** sp.Rational(1, 4)) * L(q ** sp.Rational(3, 4)) == L(q)
    assert L(q ** sp.Rational(1, 2)) ** 2 == L(q)


def test_laurent_equality_canonical_forms():
    # q + q**-1 and (q**2 + 1)/q are equal mathematically
    assert L(q + 1 / q) == L((q**2 + 1) / q)


def test_laurent_substitution():
    expr = LaurentPoly(a**2 + 1 / a**2, (a,))
    out = expr.subs({a: q**2})
    assert out == LaurentPoly(q**4 + 1 / q**4, (q,))


def test_laurent_is_polynomial():
    assert LaurentPoly(q + 1 / q, (q,)).is_laurent_polynomial()
    assert not universal_quantum_int().is_laurent_polynomial()


# --------------------------------------------------------------------------
# quantum integers (section 5.2)
# --------------------------------------------------------------------------
def test_quantum_int_small():
    assert quantum_int(1) == L(1)
    assert quantum_int(2) == L(q + 1 / q)
    assert quantum_int(3) == L(q**2 + 1 + 1 / q**2)
    assert quantum_int(4) == L(q**3 + q + 1 / q + 1 / q**3)


def test_quantum_int_negative_and_zero():
    assert quantum_int(0) == L(0)
    assert quantum_int(-3) == -quantum_int(3)


def test_quantum_int_definition():
    # [n]_q = (q**n - q**-n)/(q - q**-1)
    for n in range(1, 7):
        assert quantum_int(n) == L((q**n - q ** (-n)) / (q - 1 / q))


def test_quantum_binomial():
    assert quantum_binomial(4, 2) == L(q**4 + q**2 + 2 + 1 / q**2 + 1 / q**4)
    # symmetry [N k] = [N N-k]
    assert quantum_binomial(5, 2) == quantum_binomial(5, 3)
    # [N choose 1] = [N]
    assert quantum_binomial(4, 1) == quantum_int(4)


def test_quantum_factorial():
    assert quantum_factorial(0) == L(1)
    assert quantum_factorial(3) == (quantum_int(1) * quantum_int(2) * quantum_int(3))


def test_universal_quantum_int_specializes():
    uN = universal_quantum_int()
    # a = q**N recovers [N]_q
    for N in range(1, 6):
        spec = uN.subs({a: q**N})
        assert spec == quantum_int(N)


# --------------------------------------------------------------------------
# conversions (sections 3.5, 6.2.2) -- the keystone trefoil/Hopf checks
# --------------------------------------------------------------------------
TREFOIL_HOMFLY = LaurentPoly(-1 / a**4 + 2 / a**2 + z**2 / a**2, (a, z))
HOPF_HOMFLY = LaurentPoly((1 / a - 1 / a**3) / z + z / a, (a, z))


def test_qa_to_az_trefoil():
    # The web pipeline produces (after /[N] and a**-3) the value
    #   2a - a**-1 + a z**2  in (q, a) form; here we feed the equivalent
    #   (q, a) expression and check it converts to the (a, z) HOMFLY value.
    # Build the (q,a) expression 2a - 1/a + a (q - 1/q)**2:
    expr_qa = 2 * a - 1 / a + a * (q - 1 / q) ** 2
    framed = LaurentPoly(expr_qa / a**3, (q, a))  # multiply by a**-3
    got = qa_to_az(framed)
    assert got == TREFOIL_HOMFLY


def test_qa_to_az_hopf():
    # Hopf (Appendix A): <sigma_1^2>/[N] = [N] + a z, with [N] = (a-1/a)/(q-1/q)
    bracket = universal_quantum_int() + LaurentPoly(a * (q - 1 / q), (q, a))
    framed = LaurentPoly(bracket.expr / a**2, (q, a))
    got = qa_to_az(framed)
    assert got == HOPF_HOMFLY


def test_qa_to_az_rejects_non_symmetric():
    import pytest

    with pytest.raises(ValueError):
        qa_to_az(LaurentPoly(q + a, (q, a)))  # not invariant under q -> -q**-1


def test_homfly_to_jones_trefoil():
    assert homfly_to_jones(TREFOIL_HOMFLY) == LaurentPoly(-(t**4) + t**3 + t, (t,))


def test_homfly_to_sln_trefoil():
    assert homfly_to_sln(TREFOIL_HOMFLY, 2) == LaurentPoly(
        -1 / q**8 + 1 / q**6 + 1 / q**2, (q,)
    )
    assert homfly_to_sln(TREFOIL_HOMFLY, 3) == LaurentPoly(
        -1 / q**12 + 1 / q**8 + 1 / q**4, (q,)
    )
    assert homfly_to_sln(TREFOIL_HOMFLY, 4) == LaurentPoly(
        -1 / q**16 + 1 / q**10 + 1 / q**6, (q,)
    )


def test_homfly_to_jones_unknot():
    assert homfly_to_jones(LaurentPoly(sp.Integer(1), ())) == LaurentPoly(sp.Integer(1), (t,))
