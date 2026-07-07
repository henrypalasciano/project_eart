"""Print a table of Jones polynomials for the standard library knots.

Run: ``uv run python examples/jones_table.py``
"""

from __future__ import annotations

from knots.invariants.jones import jones
from knots.library import braid, knots


def main() -> None:
    names = ["unknot", "3_1", "4_1", "5_1", "5_2", "6_1", "6_2", "6_3"]
    width = max(len(n) for n in names)
    print(f"{'knot':<{width}}  Jones V(t)")
    print("-" * 60)
    for name in names:
        try:
            v = jones(braid(name))
            print(f"{name:<{width}}  {v}")
        except KeyError:
            pass


if __name__ == "__main__":
    main()
