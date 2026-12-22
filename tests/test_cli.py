"""End-to-end integration tests for the workbench CLI entry point."""

from pathlib import Path

from workbench.cli import main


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


def test_cli_simulate_generates_all_six_plots(tmp_path: Path) -> None:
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
