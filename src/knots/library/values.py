"""Reference polynomial values for testing (guide sections 3.4, 7.3, 10.2).

Values are stored as **strings** (parsed with ``sympy.sympify`` at test time) to
avoid bootstrapping issues.  Only values that are *anchored* -- either derived by
hand in the guide (trefoil section 6.2.3, Hopf Appendix A) or obtained from them
by the documented substitutions, and independently re-verified by this library's
cross-checks -- are recorded here.  Per the guide (section 10.2) we trust the
trefoil and Hopf hand-computations and verify everything else against them.

Conventions:
  - ``homfly``: variables ``a, z``; ``P(unknot) = 1``.
  - ``jones``:  variable ``t``;  ``t = A**-4``;  ``V(unknot) = 1``.
  - ``sl2``/``sl3``: variable ``q``; obtained from HOMFLY by ``a = q**N``,
    ``z = q - q**-1`` (normalized so the unknot is ``1``).

The right-handed trefoil is the closure of ``sigma_1^3`` (the guide default).
"""

from __future__ import annotations

REFERENCE: dict[str, dict[str, str]] = {
    "unknot": {
        "homfly": "1",
        "jones": "1",
        "sl2": "1",
        "sl3": "1",
        "kauffman_f": "1",
    },
    "unlink_2": {
        "homfly": "(a - 1/a)/z",
        "jones": "-sqrt(t) - 1/sqrt(t)",
        "kauffman_f": "(a - 1/a)/z + 1",
    },
    "3_1": {  # right-handed, closure of sigma_1^3
        "homfly": "-a**-4 + 2*a**-2 + a**-2*z**2",
        "jones": "-t**4 + t**3 + t",
        "sl2": "-q**-8 + q**-6 + q**-2",
        "sl3": "-q**-12 + q**-8 + q**-4",
        # 3-colored Jones, unnormalized (unknot -> [3]_q); validated by Markov
        # stabilization invariance, J_2 = V, J_n(unknot) = [n], and mirror symmetry.
        "j3": "(q**22 + q**20 + q**18 + q**16 + q**14 - q**8 - q**6 - q**4 + 1)/q**24",
        # Kauffman F (Dubrovnik), right-handed; validated by full invariance.
        "kauffman_f": "(a**3*z**2 + 2*a**3 + a**2*z - a*z**2 - a - z)/a**5",
    },
    "3_1_left": {  # mirror: a -> 1/a, t -> 1/t, q -> 1/q
        "homfly": "-a**4 + 2*a**2 + a**2*z**2",
        "jones": "-t**-4 + t**-3 + t**-1",
        "sl2": "-q**8 + q**6 + q**2",
        "sl3": "-q**12 + q**8 + q**4",
    },
    "4_1": {  # amphichiral
        "homfly": "a**2 + a**-2 - 1 - z**2",
        "jones": "t**2 - t + 1 - t**-1 + t**-2",
        # Kauffman F (Dubrovnik normalization); validated by full Reidemeister
        # invariance, amphichirality, and the mirror relation F(K*)=F(K)(1/a,-z).
        "kauffman_f": "(a**4*z**2 + a**4 - a**3*z**3 - a**3*z - 2*a**2*z**2 - a**2 + a*z**3 + a*z + z**2 + 1)/a**2",
    },
    "hopf+": {  # positive Hopf link, closure of sigma_1^2, writhe +2
        "homfly": "(a**-1 - a**-3)/z + a**-1*z",
        "jones": "-t**(5/2) - t**(1/2)",
    },
    "hopf-": {  # mirror of hopf+: P_{L*}(a, z) = P_L(a**-1, -z)
        "homfly": "(a**3 - a)/z - a*z",
        "jones": "-t**(-5/2) - t**(-1/2)",
    },
}


def reference(name: str, invariant: str) -> str | None:
    """The reference value string for ``name``/``invariant``, or ``None``."""
    return REFERENCE.get(name, {}).get(invariant)
