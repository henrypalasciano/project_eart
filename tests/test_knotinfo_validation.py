"""Validation against the KnotInfo / LinkInfo database and the Rosso-Jones
literature formula (requires the ``validation`` extra; skipped otherwise).

The exhaustive sweep lives in ``examples/knotinfo_validation.ipynb``; here we
pin a fast representative slice so regressions are caught by ``pytest``.
"""

from __future__ import annotations

import pytest

pytest.importorskip("database_knotinfo")

from knots.invariants.colored_jones import colored_jones  # noqa: E402
from knots.library import torus_2_n  # noqa: E402
from knots.validation import knotinfo as ki  # noqa: E402
from knots.validation.torus import rosso_jones_prediction  # noqa: E402


def _assert_all_ok(results):
    bad = [r for r in results if not r.ok]
    assert not bad, [(r.name, r.checks, r.error) for r in bad]


def test_knots_up_to_7_crossings_match_knotinfo():
    results = ki.validate_knots(7)
    assert len(results) == 15  # 0_1, 3_1 .. 7_7
    _assert_all_ok(results)
    # every invariant was actually compared on every knot (except the two
    # documented absences on the unknot row)
    summary = ki.summarize(results)
    for inv, counts in summary["per_invariant"].items():
        assert counts["fail"] == 0, inv
        assert counts["pass"] >= 14, inv


def test_links_up_to_5_crossings_match_linkinfo():
    results = ki.validate_links(5)
    # both orientation variants of L2a1, L4a1, L5a1
    assert len(results) == 6
    _assert_all_ok(results)


@pytest.mark.slow
def test_knots_8_and_9_crossings_match_knotinfo():
    results = ki.validate_knots(9)
    assert len(results) == 85
    _assert_all_ok(results)


def test_rosso_jones_torus_colored_jones():
    # literature (Rosso-Jones / Habiro-Hikami) vs the cabled JW engine
    for p in (1, 2):
        for n in (2, 3, 4):
            lit = rosso_jones_prediction(p, n, normalized=False)
            ours = colored_jones(torus_2_n(2 * p + 1), n)
            assert lit == ours, (p, n)
