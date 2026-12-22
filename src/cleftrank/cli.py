"""Command-line entry point for a single apo mmCIF."""
import argparse
from contextlib import redirect_stdout
import json
import os
from pathlib import Path
import sys
import tempfile


def write_report(path, report):
    """Publish a complete JSON document, including when replacing a previous prediction."""
    with tempfile.NamedTemporaryFile(mode="w", dir=path.parent, delete=False,
                                     encoding="utf-8", newline="\n") as tmp:
        temp_path = Path(tmp.name)
        try:
            tmp.write(report)
        except BaseException:
            tmp.close()
            temp_path.unlink(missing_ok=True)
            raise
    try:
        os.replace(temp_path, path)
    finally:
        temp_path.unlink(missing_ok=True)


def main(argv=None):
    parser = argparse.ArgumentParser(prog="cleftrank", description="Rank cryptic binding-pocket candidates.")
    sub = parser.add_subparsers(dest="command", required=True)
    predict_parser = sub.add_parser("predict", help="rank up to three sites on an apo protein")
    predict_parser.add_argument("input", type=Path, metavar="INPUT.cif", help="local protein mmCIF")
    predict_parser.add_argument("-o", "--output", type=Path, metavar="POCKETS.json",
                                help="write JSON to this file (default: standard output)")
    args = parser.parse_args(argv)
    from biotite import InvalidFileError
    from .inference import predict

    try:
        if not args.input.is_file():
            raise ValueError(f"Input file does not exist: {args.input}")
        if args.output is not None:
            if args.output.exists() and args.input.samefile(args.output):
                raise ValueError("Input CIF and output JSON must be different files")
            if not args.output.parent.is_dir():
                raise ValueError(f"Output directory does not exist: {args.output.parent}")
        # Some optional dependencies print diagnostics. Keep stdout machine-readable.
        with redirect_stdout(sys.stderr):
            result = predict(args.input)
        report = json.dumps(result, indent=2, allow_nan=False) + "\n"
        if args.output is None:
            sys.stdout.write(report)
        else:
            write_report(args.output, report)
    except (OSError, InvalidFileError, KeyError, ValueError, RuntimeError, IndexError) as exc:
        print(f"cleftrank: {exc}", file=sys.stderr)
        return 1
    return 0
