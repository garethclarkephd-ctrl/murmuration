"""Tests for Protocol H13: Wall 4 joint candidate scorecard."""

import pytest

from workbench.scoring import run_all_scores
from workbench.wall4_scorecard import (
    CANDIDATE_SPECS,
    CandidateSpec,
    STATUS_ORDER,
    evaluate_wall4_scorecard,
    format_wall4_markdown,
)


def test_wall4_no_laundering_and_expected_verdicts() -> None:
    results = run_all_scores()
    scorecards = evaluate_wall4_scorecard(results)
    by_id = {sc.candidate_id: sc for sc in scorecards}

    assert len(scorecards) == len(CANDIDATE_SPECS) == 13
    assert all(sc.overall_status in STATUS_ORDER for sc in scorecards)

    # Zero emergent candidates achieve pass-derived across all three walls.
    assert not any(
        sc.overall_status == "pass-derived"
        for sc in scorecards
        if sc.candidate_id != "C12-sm-plus-gr-control"
    )

    # Models with quantitative Wall 2/3 obstructions hit at least one fail-derived verdict.
    for cid in (
        "C01-asymmetric-lattice",
        "C02-symmetric-lattice-weak-qed",
        "C03-acoustic-bec-superfluid",
        "C04-sakharov-induced-gravity",
        "C05-lattice-spin2-rpa",
        "C06-rank2-vector-cubic",
        "C07-rank2-icosahedral",
        "C09b-gu-wen-n-type-quad",
        "C10-domain-wall-yukawa",
    ):
        assert by_id[cid].overall_status == "fail-derived", cid

    # Full strongly-interacting Gu-Wen N-type stays honestly open across all three walls.
    c09 = by_id["C09-gu-wen-n-type"]
    assert c09.overall_status == "open"
    assert all(c09.walls[w].status == "open" for w in ("wall1", "wall2", "wall3"))

    # Bosonic gravity models with no fermion sector stay open on Wall 3 (never pass).
    for cid in (
        "C06-rank2-vector-cubic",
        "C07-rank2-icosahedral",
        "C08-gu-wen-l-type",
        "C09-gu-wen-n-type",
        "C09b-gu-wen-n-type-quad",
    ):
        assert by_id[cid].walls["wall3"].status == "open", cid
        assert by_id[cid].walls["wall3"].binding_check == "unmodeled", cid

    # Gu-Wen L-type has no Wall 1/3 model and fails Wall 2 on dispersion index.
    assert by_id["C08-gu-wen-l-type"].walls["wall2"].status == "fail-derived"

    # Best-case composite passes only via assumed inputs.
    c11 = by_id["C11-smg-strong-uv-ideal"]
    assert c11.overall_status == "pass-assumed"
    assert c11.n_pass_assumed >= 6
    assert c11.n_fail_derived == 0

    # Only SM + GR control achieves pass-reference across all three walls (no Wall 3 check on Wall 1).
    c12 = by_id["C12-sm-plus-gr-control"]
    assert c12.overall_status == "pass-reference"
    assert all(c12.walls[w].status == "pass-reference" for w in ("wall1", "wall2", "wall3"))
    assert c12.walls["wall1"].binding_check == "H04-spin2-gr/GW170817_SPEED"


def test_wall4_worst_margin_stays_scoped_to_binding_status_class() -> None:
    """C10's binding fail-derived check is EW_OBLIQUE_S (~2.77x -> 10^0.44x), not assumed Z_POLE_N_NU (270x)."""
    import math

    by_id = {sc.candidate_id: sc for sc in evaluate_wall4_scorecard(run_all_scores())}
    c10 = by_id["C10-domain-wall-yukawa"]
    assert c10.binding_check == "H06-yukawa-mirror/EW_OBLIQUE_S"
    assert c10.worst_margin_log10 is not None
    expected_log10 = math.log10((12.0 / (6.0 * math.pi)) / 0.23)
    assert math.isclose(c10.worst_margin_log10, expected_log10, rel_tol=1e-3)
    assert c10.walls["wall3"].worst_margin_log10 is not None
    assert math.isclose(c10.walls["wall3"].worst_margin_log10, expected_log10, rel_tol=1e-3)


def test_wall4_assumed_pass_cannot_override_derived_failure() -> None:
    results = run_all_scores()
    mixed = CandidateSpec(
        candidate_id="TEST-mixed",
        short_label="Mixed",
        description="Assumed pass paired with derived fail",
        wall1=("H02-strong-uv-rg", "H02-weak-qed-rg"),
        wall2=(),
        wall3=(),
    )
    sc = evaluate_wall4_scorecard(results, specs=(mixed,))[0]
    assert sc.walls["wall1"].status == "fail-derived"
    assert sc.overall_status == "fail-derived"
    assert sc.n_pass_assumed == 2
    assert sc.n_fail_derived == 2


def test_wall4_invalid_selector_raises() -> None:
    results = run_all_scores()
    bad = CandidateSpec(
        candidate_id="TEST-bad",
        short_label="Bad",
        description="Nonexistent model id",
        wall1=("H99-does-not-exist",),
        wall2=(),
        wall3=(),
    )
    with pytest.raises(KeyError, match="H99-does-not-exist"):
        evaluate_wall4_scorecard(results, specs=(bad,))


def test_wall4_markdown_contains_all_candidates() -> None:
    text = format_wall4_markdown(evaluate_wall4_scorecard(run_all_scores()))
    assert "## Wall 4 Joint Candidate Scorecard (Protocol H13)" in text
    for spec in CANDIDATE_SPECS:
        assert spec.candidate_id in text
