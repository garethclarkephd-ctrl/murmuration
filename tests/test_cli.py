"""End-to-end integration tests for the workbench CLI entry point."""

import math
from pathlib import Path

from workbench.bounds import E_PL_GEV
from workbench.cli import format_matrix_markdown, main, run_all_scores


def test_cli_score_writes_falsification_matrix(tmp_path: Path) -> None:
    matrix_path = tmp_path / "falsification-matrix.md"
    rc = main(["score", "--write-matrix", "--matrix-path", str(matrix_path)])
    assert rc == 0
    assert matrix_path.exists()
    text = matrix_path.read_text(encoding="utf-8")
    for token in (
        "H01-symmetric-planck",
        "H02-weak-qed-rg",
        "CRAB_CHERENKOV_1P4PEV",
        "H03-static-acoustic",
        "H03-einstein-gr",
        "CASSINI_PPN_GAMMA",
        "H04-scalar-bec-backreaction",
        "H04-spin2-gr",
        "GW_TENSOR_POLARIZATIONS",
        "H05-naive-lattice",
        "H05-domain-wall",
        "NET_CHIRAL_INDEX",
        "H06-yukawa-mirror",
        "H06-smg-gap",
        "EW_OBLIQUE_S",
    ):
        assert token in text, f"Missing expected matrix token: {token}"
    assert "| pass |" in text
    assert "| fail |" in text


def test_every_score_states_its_basis() -> None:
    results = run_all_scores()
    basis = {(r.model_id, r.bound_id): r.basis for r in results}
    for r in results:
        if r.status == "open":
            assert r.basis is None
        else:
            assert r.basis in ("derived", "assumed", "reference"), (r.model_id, r.bound_id)
    # Values set by hand, or fixed by an input chosen to clear the bound, must not read as derived.
    for key in (
        ("H02-strong-uv-rg", "CRAB_CHERENKOV_1P4PEV"),
        ("H06-smg-gap", "EW_OBLIQUE_S"),
        ("H06-smg-gap", "Z_POLE_N_NU"),
        ("H06-smg-gap", "NET_CHIRAL_INDEX"),
    ):
        assert basis[key] == "assumed", key
    assert all(b == "reference" for (m, _), b in basis.items() if m in ("H03-einstein-gr", "H04-spin2-gr"))
    assert all(r.basis_note for r in results if r.basis == "assumed")
    index = next(r for r in results if (r.model_id, r.bound_id) == ("H05-domain-wall", "NET_CHIRAL_INDEX"))
    assert index.basis == "derived"
    assert "2+1D" in index.basis_note


def test_committed_matrix_matches_generator() -> None:
    committed = Path(__file__).resolve().parents[1] / "research" / "falsification-matrix.md"
    assert committed.read_text(encoding="utf-8") == format_matrix_markdown(run_all_scores())


def test_quadratic_dispersion_scale_uses_lhaaso_convention() -> None:
    # E^2 = p^2 c^2 [1 - (E / E_QG,2)^2] against (2 sin(k / 2))^2 = k^2 (1 - k^2 / 12) gives E_QG,2 = sqrt(12) / a.
    k = 1e-2
    from_lattice = k / math.sqrt(1.0 - (2.0 * math.sin(k / 2.0) / k) ** 2)
    row = next(r for r in run_all_scores() if (r.model_id, r.bound_id) == ("H01-symmetric-planck", "GRB_LIV_N2"))
    assert row.predicted is not None
    assert math.isclose(row.predicted / E_PL_GEV, from_lattice, rel_tol=1e-4)


def test_matrix_reports_basis_and_mirror_generation_count() -> None:
    text = format_matrix_markdown(run_all_scores())
    assert "| Status | Basis |" in text
    assert "three Yukawa mirror generations" in text
    assert "one generation alone gives $0.2122$" in text


def test_cli_simulate_generates_all_eight_plots(tmp_path: Path) -> None:
    out_dir = tmp_path / "plots"
    rc = main(["simulate", "--out-dir", str(out_dir)])
    assert rc == 0
    expected = [
        "01-lattice-dispersion.png",
        "02-double-slit-fringes.png",
        "03-acoustic-metric-bending.png",
        "04-chadha-nielsen-rg-flow.png",
        "05-ppn-light-bending-comparison.png",
        "06-sonic-horizon-trapping.png",
        "07-nielsen-ninomiya-doublers.png",
        "08-domain-wall-and-smg.png",
    ]
    for name in expected:
        p = out_dir / name
        assert p.exists(), f"Missing expected plot: {name}"
        assert p.stat().st_size > 5_000, f"Plot looks empty: {name}"
