"""Command line: `confcheck fetch` then `confcheck run`."""
from __future__ import annotations

import argparse
from pathlib import Path

from . import data, experiment, report


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(prog="confcheck", description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    p_fetch = sub.add_parser("fetch", help="download and fingerprint-check the public table")
    p_fetch.add_argument("--path", default=str(data.DEFAULT_PATH))

    p_run = sub.add_parser("run", help="run the coverage experiment and write results/")
    p_run.add_argument("--path", default=str(data.DEFAULT_PATH))
    p_run.add_argument("--seeds", type=int, default=10)
    p_run.add_argument("--alpha", type=float, default=0.1)
    p_run.add_argument("--outdir", default="results")

    args = parser.parse_args(argv)

    if args.command == "fetch":
        print(f"verified: {data.fetch(Path(args.path))}")
        return 0

    df = data.load(Path(args.path))
    print(f"{len(df)} molecules loaded")
    rows = experiment.run(df, seeds=range(args.seeds), alpha=args.alpha)
    summary = experiment.summarise(rows, args.alpha)
    out = Path(args.outdir)
    report.write_json(summary, rows, out / "results.json")
    report.write_markdown(summary, out / "RESULTS.md", args.alpha)
    report.write_figure(summary, out / "coverage.png", args.alpha)
    print(report.markdown_table(summary))
    print(f"\nwrote {out / 'RESULTS.md'}, {out / 'results.json'}, {out / 'coverage.png'}")
    return 0
