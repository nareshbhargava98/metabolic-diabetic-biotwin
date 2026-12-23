"""Command-line interface producing a readable digital-twin report."""

from __future__ import annotations

import argparse
from pathlib import Path

from . import report


def build_parser() -> argparse.ArgumentParser:
    """Construct the argument parser for the ``biotwin-report`` console script."""
    parser = argparse.ArgumentParser(
        prog="biotwin-report",
        description=(
            "Mechanistic glucose-insulin digital twin on simulated subjects. "
            "Research and educational use only; this tool gives no medical advice."
        ),
    )
    parser.add_argument(
        "section",
        nargs="?",
        default="all",
        choices=["all", "ogtt", "incretin", "renal"],
        help="Section to run (default: all).",
    )
    parser.add_argument("--subjects", type=int, default=120, help="Virtual cohort size.")
    parser.add_argument("--horizon-years", type=float, default=10.0, help="Renal projection horizon.")
    parser.add_argument("--out", type=Path, default=None, help="Optional path to also write the report.")
    return parser


def main(argv: list[str] | None = None) -> int:
    """Entry point. Returns a process exit code."""
    args = build_parser().parse_args(argv)
    if args.subjects < 1:
        raise SystemExit("--subjects must be at least 1")

    if args.section == "all":
        text = report.build_report(args.subjects, args.horizon_years)
    elif args.section == "ogtt":
        text = report.ogtt_section()
    elif args.section == "incretin":
        text = report.incretin_section()
    else:
        text = report.renal_section(args.subjects, args.horizon_years)

    print(text)
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(text, encoding="utf-8")
        print(f"[written] {args.out}")
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
