"""Wall 4 joint candidate scorecard aggregating Walls 1, 2, and 3 (Protocol H13).

Evaluates twelve emergent-substrate archetypes simultaneously across all three walls
strictly from ``CheckResult`` rows produced by ``workbench.scoring.run_all_scores()``,
enforcing a no-laundering lattice:

    fail-derived > fail-assumed > open > pass-assumed > pass-derived > pass-reference

An ``assumed`` pass never overrides a ``derived`` failure, and a missing sector (e.g. a
bosonic gravity model with no fermion sector) scores ``open`` rather than ``pass``.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Sequence

from workbench.bounds import CheckResult

WALL_KEYS: tuple[str, ...] = ("wall1", "wall2", "wall3")

# Worst-first precedence for aggregating individual CheckResult rows.
STATUS_ORDER: tuple[str, ...] = (
    "pass-reference",
    "pass-derived",
    "pass-assumed",
    "open",
    "fail-assumed",
    "fail-derived",
)
_STATUS_RANK: dict[str, int] = {name: idx for idx, name in enumerate(STATUS_ORDER)}

# Selector accepts either a whole model_id ("H01-symmetric-planck") or a single (model_id, bound_id) pair.
CheckSelector = str | tuple[str, str]


@dataclass(frozen=True)
class CandidateSpec:
    """Mapping from one candidate archetype to its Wall 1, Wall 2, and Wall 3 checks."""

    candidate_id: str
    short_label: str
    description: str
    wall1: tuple[CheckSelector, ...]
    wall2: tuple[CheckSelector, ...]
    wall3: tuple[CheckSelector, ...]
    caveat: str = ""


@dataclass(frozen=True)
class WallVerdict:
    """Aggregated verdict for one candidate on one wall."""

    wall: str
    status: str  # one of STATUS_ORDER
    binding_check: str  # e.g. "H02-weak-qed-rg/CRAB_CHERENKOV_1P4PEV" or "unmodeled"
    worst_margin_log10: float | None  # log10 violation factor for failures, None if no finite failure
    n_pass_derived: int
    n_pass_assumed: int
    n_pass_reference: int
    n_open: int
    n_fail_assumed: int
    n_fail_derived: int


@dataclass(frozen=True)
class CandidateScorecard:
    """Joint Wall 1 + Wall 2 + Wall 3 scorecard row for one candidate archetype."""

    candidate_id: str
    short_label: str
    description: str
    walls: dict[str, WallVerdict]
    overall_status: str
    binding_wall: str
    binding_check: str
    worst_margin_log10: float | None
    n_pass_derived: int
    n_pass_assumed: int
    n_pass_reference: int
    n_open: int
    n_fail_assumed: int
    n_fail_derived: int
    caveat: str = ""


# Exact fixed candidate roster matching Protocol H13 Section 2.
CANDIDATE_SPECS: tuple[CandidateSpec, ...] = (
    CandidateSpec(
        candidate_id="C01-asymmetric-lattice",
        short_label="C01 Asym. lattice",
        description="Parity-broken lattice (1e16 GeV UV)",
        wall1=("H01-asymmetric-gut",),
        wall2=("H03-static-acoustic",),
        wall3=("H05-naive-lattice",),
    ),
    CandidateSpec(
        candidate_id="C02-symmetric-lattice-weak-qed",
        short_label="C02 Sym. + weak QED",
        description="Inversion-symmetric Planck lattice, weak QED RG",
        wall1=("H01-symmetric-planck", "H02-weak-qed-rg"),
        wall2=("H03-static-acoustic",),
        wall3=("H05-naive-lattice",),
    ),
    CandidateSpec(
        candidate_id="C03-acoustic-bec-superfluid",
        short_label="C03 Acoustic / BEC",
        description="Phononic superfluid / BEC analogue gravity",
        wall1=("H01-symmetric-planck", "H02-weak-qed-rg"),
        wall2=("H03-static-acoustic", "H04-scalar-bec-backreaction"),
        wall3=("H05-naive-lattice",),
    ),
    CandidateSpec(
        candidate_id="C04-sakharov-induced-gravity",
        short_label="C04 Sakharov induced",
        description="One-loop SM matter on assumed background metric",
        wall1=("H02-weak-qed-rg",),
        wall2=("H07-induced-gravity",),
        wall3=("H05-domain-wall",),
        caveat="assumes background metric and extra dimension for domain-wall fermions",
    ),
    CandidateSpec(
        candidate_id="C05-lattice-spin2-rpa",
        short_label="C05 Lattice spin-2 RPA",
        description="Metric-free 3D cubic matter with spin-2 channel",
        wall1=("H01-symmetric-planck",),
        wall2=("H07-lattice-spin2-shared",),
        wall3=("H05-naive-lattice",),
    ),
    CandidateSpec(
        candidate_id="C06-rank2-vector-cubic",
        short_label="C06 Rank-2 M2 cubic",
        description="Traceless vector-charge U(1) on cubic lattice",
        wall1=("H02-weak-qed-rg",),
        wall2=("H08-rank2-vector-cubic", "H09-rank2-vector-matter", "H11-linearized-fp"),
        wall3=(),
        caveat="bosonic gravity model; no fermion sector",
    ),
    CandidateSpec(
        candidate_id="C07-rank2-icosahedral",
        short_label="C07 Rank-2 I_h",
        description="Traceless rank-2 U(1) on icosahedral I_h geometry",
        wall1=("H02-weak-qed-rg",),
        wall2=("H10-icosahedral-rank4", "H10-icosahedral-rank6", "H09-rank2-vector-matter"),
        wall3=(),
        caveat="bosonic quasicrystal/cluster; rank-6 l=6 anisotropy persists",
    ),
    CandidateSpec(
        candidate_id="C08-gu-wen-l-type",
        short_label="C08 Gu-Wen L-type",
        description="Gu & Wen (2012) L-type qubit model (w ~ k^3)",
        wall1=(),
        wall2=("H08-gu-wen-l-type",),
        wall3=(),
        caveat="bosonic spin model; reliable w ~ k^3 dispersion",
    ),
    CandidateSpec(
        candidate_id="C09-gu-wen-n-type",
        short_label="C09 Gu-Wen N-type",
        description="Gu & Wen (2012) strongly-interacting N-type model (full)",
        wall1=(),
        wall2=("H12-gu-wen-n-type",),
        wall3=(),
        caveat="full-model gates remain open (4.50 PB ED wall at L=2, n_G=2)",
    ),
    CandidateSpec(
        candidate_id="C09b-gu-wen-n-type-quad",
        short_label="C09b N-type (quad.)",
        description="Gu & Wen (2012) N-type uncontrolled quadratic expansion",
        wall1=(),
        wall2=("H12-gu-wen-n-type-quadratic-aniso",),
        wall3=(),
        caveat="conditional on uncontrolled spin-wave expansion with generic j_T=2 j_E",
    ),
    CandidateSpec(
        candidate_id="C10-domain-wall-yukawa",
        short_label="C10 DW + Yukawa",
        description="4+1D domain wall + 3+1D Yukawa mirror sector",
        wall1=("H01-symmetric-planck",),
        wall2=(),
        wall3=("H05-domain-wall", "H06-yukawa-mirror"),
        caveat="fermion sector only; no gravity dynamics",
    ),
    CandidateSpec(
        candidate_id="C11-smg-strong-uv-ideal",
        short_label="C11 Best-case assumed",
        description="Sym. lattice + strong UV + isotropic + universal + SMG",
        wall1=("H01-symmetric-planck", "H02-strong-uv-rg"),
        wall2=(
            ("H07-induced-gravity", "GW_TENSOR_POLARIZATIONS"),
            ("H08-rank2-vector-isotropic", "GW_LINEAR_BIREFRINGENCE"),
            "H09-rank2-universal-assumed",
        ),
        wall3=("H06-smg-gap",),
        caveat="requires unproven gamma>=1.405, E_g=T_2g, universality, and 3+1D SMG; linear/nonlinear GR omitted",
    ),
    CandidateSpec(
        candidate_id="C12-sm-plus-gr-control",
        short_label="C12 SM + GR control",
        description="Standard Model + nonlinear General Relativity (control)",
        wall1=(("H04-spin2-gr", "GW170817_SPEED"),),
        wall2=("H03-einstein-gr", "H04-spin2-gr", "H09-linearized-gr-control", "H11-einstein-gr-control"),
        wall3=(("H05-domain-wall", "CHIRAL_GAUGE_ANOMALY_U1Y3"),),
        caveat="reference baseline (exact Lorentz invariance & chiral SM assumed by definition)",
    ),
)


def _classify_check(res: CheckResult) -> str:
    if res.status == "open":
        return "open"
    basis = res.basis or "derived"
    if res.status == "pass":
        return f"pass-{basis}"
    return f"fail-{basis}"


def _violation_log10(res: CheckResult) -> float | None:
    """Return log10 violation factor (> 0) for a failing CheckResult, or None if not applicable."""
    if res.status != "fail" or res.predicted is None:
        return None
    if math.isinf(res.predicted):
        return None
    if res.limit <= 0.0:
        return None
    if res.predicted <= 0.0:
        # Lower-bound failure with predicted == 0 (e.g. 0 < 2 tensor modes): no finite ratio.
        return None
    ratio = res.predicted / res.limit
    if ratio < 1.0:
        ratio = res.limit / res.predicted
    return float(math.log10(max(ratio, 1.0)))


def _select_checks(selectors: Sequence[CheckSelector], results: Sequence[CheckResult]) -> list[CheckResult]:
    matched: list[CheckResult] = []
    for sel in selectors:
        if isinstance(sel, tuple):
            mid, bid = sel
            found = [r for r in results if r.model_id == mid and r.bound_id == bid]
        else:
            found = [r for r in results if r.model_id == sel]
        if not found:
            raise KeyError(f"Wall 4 selector matched no CheckResult rows: {sel!r}")
        matched.extend(found)
    return matched


def _aggregate_wall(
    wall: str,
    selectors: Sequence[CheckSelector],
    results: Sequence[CheckResult],
    *,
    is_reference_control: bool = False,
) -> WallVerdict:
    if not selectors:
        return WallVerdict(
            wall=wall,
            status="open",
            binding_check="unmodeled",
            worst_margin_log10=None,
            n_pass_derived=0,
            n_pass_assumed=0,
            n_pass_reference=0,
            n_open=1,
            n_fail_assumed=0,
            n_fail_derived=0,
        )

    matched = _select_checks(selectors, results)
    counts = {name: 0 for name in STATUS_ORDER}
    worst_status = "pass-reference"
    binding_check = f"{matched[0].model_id}/{matched[0].bound_id}"
    worst_log10: float | None = None

    for r in matched:
        cls = _classify_check(r)
        if is_reference_control and cls == "pass-derived":
            cls = "pass-reference"
        counts[cls] += 1
        mlog = _violation_log10(r)
        if _STATUS_RANK[cls] > _STATUS_RANK[worst_status]:
            worst_status = cls
            binding_check = f"{r.model_id}/{r.bound_id}"
            worst_log10 = mlog
        elif cls == worst_status and cls.startswith("fail-") and mlog is not None:
            # Track the largest quantitative failure multiple within the binding status class only.
            if worst_log10 is None or mlog > worst_log10:
                worst_log10 = mlog
                binding_check = f"{r.model_id}/{r.bound_id}"

    return WallVerdict(
        wall=wall,
        status=worst_status,
        binding_check=binding_check,
        worst_margin_log10=worst_log10,
        n_pass_derived=counts["pass-derived"],
        n_pass_assumed=counts["pass-assumed"],
        n_pass_reference=counts["pass-reference"],
        n_open=counts["open"],
        n_fail_assumed=counts["fail-assumed"],
        n_fail_derived=counts["fail-derived"],
    )


def evaluate_wall4_scorecard(
    results: Sequence[CheckResult],
    specs: Sequence[CandidateSpec] = CANDIDATE_SPECS,
) -> list[CandidateScorecard]:
    """Aggregate CheckResult rows into the Protocol H13 Wall 4 joint candidate scorecard."""
    scorecards: list[CandidateScorecard] = []
    for spec in specs:
        is_ref = spec.candidate_id == "C12-sm-plus-gr-control"
        w1 = _aggregate_wall("wall1", spec.wall1, results, is_reference_control=is_ref)
        w2 = _aggregate_wall("wall2", spec.wall2, results, is_reference_control=is_ref)
        w3 = _aggregate_wall("wall3", spec.wall3, results, is_reference_control=is_ref)
        walls = {"wall1": w1, "wall2": w2, "wall3": w3}

        overall = "pass-reference"
        binding_wall = "wall1"
        binding_check = w1.binding_check
        worst_log10: float | None = None
        for wk in WALL_KEYS:
            wv = walls[wk]
            if _STATUS_RANK[wv.status] > _STATUS_RANK[overall]:
                overall = wv.status
                binding_wall = wk
                binding_check = wv.binding_check
                worst_log10 = wv.worst_margin_log10
            elif wv.status == overall and wv.status.startswith("fail-") and wv.worst_margin_log10 is not None:
                if worst_log10 is None or wv.worst_margin_log10 > worst_log10:
                    worst_log10 = wv.worst_margin_log10
                    binding_wall = wk
                    binding_check = wv.binding_check

        scorecards.append(
            CandidateScorecard(
                candidate_id=spec.candidate_id,
                short_label=spec.short_label,
                description=spec.description,
                walls=walls,
                overall_status=overall,
                binding_wall=binding_wall,
                binding_check=binding_check,
                worst_margin_log10=worst_log10,
                n_pass_derived=sum(walls[wk].n_pass_derived for wk in WALL_KEYS),
                n_pass_assumed=sum(walls[wk].n_pass_assumed for wk in WALL_KEYS),
                n_pass_reference=sum(walls[wk].n_pass_reference for wk in WALL_KEYS),
                n_open=sum(walls[wk].n_open for wk in WALL_KEYS),
                n_fail_assumed=sum(walls[wk].n_fail_assumed for wk in WALL_KEYS),
                n_fail_derived=sum(walls[wk].n_fail_derived for wk in WALL_KEYS),
                caveat=spec.caveat,
            )
        )
    return scorecards


def format_wall4_markdown(scorecards: Sequence[CandidateScorecard]) -> str:
    """Format the Wall 4 joint candidate scorecard as deterministic Markdown."""
    lines = [
        "## Wall 4 Joint Candidate Scorecard (Protocol H13)",
        "",
        "Strict no-laundering aggregation across Walls 1, 2, and 3: "
        "`fail-derived > fail-assumed > open > pass-assumed > pass-derived > pass-reference`. "
        "An `assumed` pass never overrides a `derived` failure, and unmodeled sectors score `open`.",
        "",
        "| Candidate | Wall 1 | Wall 2 | Wall 3 | Joint | Worst margin | Binding check |",
        "| --- | --- | --- | --- | --- | --- | --- |",
    ]
    for sc in scorecards:
        margin = f"10^{sc.worst_margin_log10:.1f}x" if sc.worst_margin_log10 is not None else "n/a"
        lines.append(
            f"| `{sc.candidate_id}` | {sc.walls['wall1'].status} | {sc.walls['wall2'].status} | "
            f"{sc.walls['wall3'].status} | **{sc.overall_status}** | `{margin}` | `{sc.binding_check}` |"
        )
    return "\n".join(lines)
