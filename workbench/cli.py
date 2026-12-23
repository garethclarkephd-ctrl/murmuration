"""Command-line entry point for scoring hypotheses and rendering diagnostic plots."""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Sequence

from workbench.plots import run_simulations
from workbench.scoring import format_matrix_markdown, run_all_scores

__all__ = [
    "build_parser",
    "format_matrix_markdown",
    "main",
    "run_all_scores",
    "run_simulations",
]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="workbench", description="Murmuration falsification workbench")
    sub = parser.add_subparsers(dest="command", required=True)

    p_score = sub.add_parser("score", help="Score the H01-H12 models against their bounds")
    p_score.add_argument("--write-matrix", action="store_true", help="Write research/falsification-matrix.md")
    p_score.add_argument(
        "--matrix-path",
        default="research/falsification-matrix.md",
        help="Output path for the generated markdown falsification matrix",
    )

    p_sim = sub.add_parser("simulate", help="Generate all fifteen simulation plots")
    p_sim.add_argument("--out-dir", default="outputs", help="Directory for generated PNG figures")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command == "score":
        results = run_all_scores()
        md = format_matrix_markdown(results)
        print(md)
        if args.write_matrix:
            out_path = Path(args.matrix_path)
            out_path.parent.mkdir(parents=True, exist_ok=True)
            out_path.write_text(md, encoding="utf-8")
        return 0

    if args.command == "simulate":
        paths = run_simulations(Path(args.out_dir))
        for p in paths:
            print(f"Wrote {p}")
        return 0

    return 2
