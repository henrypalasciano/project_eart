"""Micro-benchmarks for the knots library engines.

Run: ``uv run python benchmarks/bench.py [--json OUT.json] [--heavy]``

Times a representative computation per engine (fresh caches per repetition are
NOT enforced -- the numbers reflect library-level user experience, including
the engines' internal memoization, which is reset per call anyway since memo
dicts are per-call).
"""

from __future__ import annotations

import argparse
import json
import time


def _timed(fn, *args, repeat: int = 1, **kwargs):
    best = float("inf")
    result = None
    for _ in range(repeat):
        t0 = time.perf_counter()
        result = fn(*args, **kwargs)
        best = min(best, time.perf_counter() - t0)
    return best, result


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default=None, help="write results to this JSON file")
    ap.add_argument("--heavy", action="store_true", help="include the heavy cases")
    args = ap.parse_args()

    # imports inside main so import time is not measured
    from knots.invariants.colored_jones import colored_jones
    from knots.invariants.homfly import homfly, homfly_via_webs
    from knots.invariants.jones import jones
    from knots.invariants.kauffman_f import kauffman_f
    from knots.invariants.sl_n import sl_n_via_rmatrix
    from knots.library import braid, torus_2_n
    from knots.skein.homfly_skein import homfly_skein

    cases = [
        ("jones(6_3)", lambda: jones(braid("6_3"))),
        ("jones(T(2,9))", lambda: jones(torus_2_n(9))),
        ("homfly_skein(6_1)", lambda: homfly_skein(braid("6_1"))),
        ("homfly_skein(6_2)", lambda: homfly_skein(braid("6_2"))),
        ("homfly_via_webs(T(2,7))", lambda: homfly_via_webs(torus_2_n(7))),
        ("kauffman_f(6_2)", lambda: kauffman_f(braid("6_2"))),
        ("kauffman_f(6_3)", lambda: kauffman_f(braid("6_3"))),
        ("sl_n_rmatrix(6_1, N=4)", lambda: sl_n_via_rmatrix(braid("6_1"), 4)),
        ("colored_jones(3_1, n=3)", lambda: colored_jones(braid("3_1"), 3)),
        ("colored_jones(5_2, n=3)", lambda: colored_jones(braid("5_2"), 3)),
    ]
    if args.heavy:
        cases += [
            ("colored_jones(3_1, n=4)", lambda: colored_jones(braid("3_1"), 4)),
            ("homfly(T(2,11)) [auto]", lambda: homfly(torus_2_n(11))),
            ("kauffman_f(T(2,7))", lambda: kauffman_f(torus_2_n(7))),
        ]

    results: dict[str, float] = {}
    width = max(len(name) for name, _ in cases)
    for name, fn in cases:
        dt, value = _timed(fn)
        results[name] = dt
        print(f"{name:<{width}} : {dt:8.3f} s    -> {str(value)[:60]}")

    total = sum(results.values())
    print(f"{'TOTAL':<{width}} : {total:8.3f} s")
    if args.json:
        with open(args.json, "w") as fh:
            json.dump(results, fh, indent=2)
        print(f"wrote {args.json}")


if __name__ == "__main__":
    main()
