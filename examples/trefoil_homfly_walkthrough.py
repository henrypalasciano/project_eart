"""Trefoil HOMFLY via MOY web calculus -- the central case study (guide 6.2.3).

Run: ``uv run python examples/trefoil_homfly_walkthrough.py``

This reproduces, with the library's own symbolic arithmetic, every intermediate
value of the right-handed trefoil (closure of sigma_1^3) HOMFLY computation.
"""

from __future__ import annotations

import sympy as sp

from knots.algebra import laurent
from knots.algebra.laurent import LaurentPoly
from knots.algebra.quantum import universal_quantum_int
from knots.diagrams.braid import BraidWord
from knots.skein.moy import web_walkthrough

q, a, z = laurent.q, laurent.a, laurent.z


def main() -> None:
    print("=" * 70)
    print("HOMFLY of the right-handed trefoil 3_1 = closure of sigma_1^3")
    print("via MOY web calculus (guide section 6.2.3)")
    print("=" * 70)

    wt = web_walkthrough(BraidWord(2, (1, 1, 1)))
    print(f"\nwrithe w = {wt['writhe']},  crossings n = {wt['n_crossings']}")
    print(f"states enumerated: 2^{wt['n_crossings']} = {2 ** wt['n_crossings']}")

    print("\n-- states grouped by number of H-resolutions --")
    N = universal_quantum_int()
    Nm1 = LaurentPoly(q * N.expr - a, (q, a))
    labels = {
        0: "q^3 . cl(I)            = q^3 [N]^2",
        1: "-3 q^2 . cl(H)         = -3 q^2 [N][N-1]",
        2: "3 q . cl(H^2)          = 3 q [2][N][N-1]",
        3: "- cl(H^3)              = -[2]^2 [N][N-1]",
    }
    for nH in sorted(wt["grouped_by_H"]):
        print(f"  {nH} H : {labels.get(nH, '')}")
        print(f"        value = {wt['grouped_by_H'][nH]}")

    print("\n-- assembled bracket <sigma_1^3> --")
    expect = (
        LaurentPoly(q**3, (q,)) * N * N
        + LaurentPoly(1 - q**2 - 1 / q**2, (q,)) * N * Nm1
    )
    print(f"  <K>            = {wt['bracket_qa']}")
    print(f"  = q^3 [N]^2 + (1 - q^2 - q^-2) [N][N-1]  ?  {wt['bracket_qa'] == expect}")

    print("\n-- normalize (divide by the unknot value [N]) --")
    print(f"  <K> / [N]      = {wt['normalized_qa']}")
    print("  (this is the (q,a) form of  2a - a^-1 + a z^2)")

    print("\n-- framing correction a^-w and (q,a) -> (a,z) --")
    result = wt["homfly_az"]
    target = LaurentPoly(-1 / a**4 + 2 / a**2 + z**2 / a**2, (a, z))
    print(f"  P(3_1)(a,z)    = {result}")
    print(f"  = -a^-4 + 2 a^-2 + a^-2 z^2  ?  {result == target}")

    print("\nDONE.")


if __name__ == "__main__":
    main()
