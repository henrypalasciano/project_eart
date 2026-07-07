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


def test_10_136_double_braid_notation_parses():
    # 10_136 tabulates two alternative braid words; the first is used
    row = next(r for r in ki.load_knots() if r.get("name") == "10_136")
    braid = ki.parse_braid_notation(row["braid_notation"])
    assert braid.closure_n_components() == 1
    res = ki.validate_row(row, invariants=("jones", "determinant"))
    assert res.ok and res.checks == {"jones": True, "determinant": True}


def test_10_125_kauffman_mirror_exception():
    # 10_125 is one of the six knots (9_42, 10_48, 10_71, 10_91, 10_104,
    # 10_125) whose chirality Jones/HOMFLY cannot detect but Kauffman can;
    # KnotInfo's kauffman entry for it belongs to the mirror of the row's
    # own braid word.  Everything else matches directly.
    row = next(r for r in ki.load_knots() if r.get("name") == "10_125")
    res = ki.validate_row(row)
    assert res.checks["kauffman"] == "mirror"
    assert all(v is True for k, v in res.checks.items() if k != "kauffman")
    # the other five HOMFLY-blind chiral knots match Kauffman directly,
    # pinning our engine's chirality handling
    for name in ("9_42", "10_48", "10_71", "10_91", "10_104"):
        r2 = next(r for r in ki.load_knots() if r.get("name") == name)
        assert ki.validate_row(r2, invariants=("kauffman",)).checks["kauffman"] is True, name


def test_rosso_jones_torus_colored_jones():
    # literature (Rosso-Jones / Habiro-Hikami) vs the cabled JW engine
    for p in (1, 2):
        for n in (2, 3, 4):
            lit = rosso_jones_prediction(p, n, normalized=False)
            ours = colored_jones(torus_2_n(2 * p + 1), n)
            assert lit == ours, (p, n)
