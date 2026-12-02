"""Command-line interface: `diann-qc init-metadata` and `diann-qc run`."""

import argparse
from pathlib import Path

from diann_qc.load import load_report
from diann_qc.metadata import write_metadata_template
from diann_qc.report import OUTPUT_DIR_NAME, run_qc


def main() -> None:
    """Entry point for the `diann-qc` command."""
    parser = argparse.ArgumentParser(
        prog="diann-qc", description="Instrument-focused QC for DIA-NN 2.x reports."
    )
    commands = parser.add_subparsers(dest="command", required=True)

    init = commands.add_parser("init-metadata", help="write a QC sample sheet to edit in Excel")
    init.add_argument("report", help="DIA-NN report.parquet")
    init.add_argument(
        "-o",
        "--output",
        help=f"sample sheet to write (default: {OUTPUT_DIR_NAME}/qc_metadata.csv "
        "next to the report)",
    )

    run = commands.add_parser("run", help="run all QC modules and save plots and metrics")
    run.add_argument("report", help="DIA-NN report.parquet")
    run.add_argument("-m", "--metadata", help="edited QC sample sheet (optional)")
    run.add_argument(
        "-o", "--output-dir", help=f"output folder (default: {OUTPUT_DIR_NAME} next to the report)"
    )
    run.add_argument("--color-by", choices=["batch", "group", "none"], default="batch")
    run.add_argument("--title", help="title prefix for plots (default: report file name)")

    args = parser.parse_args()

    if args.command == "init-metadata":
        report = Path(args.report)
        output = (
            Path(args.output)
            if args.output
            else report.parent / OUTPUT_DIR_NAME / "qc_metadata.csv"
        )
        output.parent.mkdir(parents=True, exist_ok=True)
        template = write_metadata_template(load_report(report), output)
        print(
            f"wrote {output} ({template.height} runs): check injection_order, fill in sample/group"
        )
    elif args.command == "run":
        color_by = None if args.color_by == "none" else args.color_by
        print(f"running QC on {args.report}")
        run_qc(args.report, args.metadata, args.output_dir, color_by=color_by, title=args.title)
