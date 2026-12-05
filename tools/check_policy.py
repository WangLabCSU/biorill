"""Check commit subjects and the sample grid of machine-readable benchmark reports."""
import argparse
import csv
from pathlib import Path
import re
import subprocess


def check_subject(subject):
    return re.fullmatch(
        r"(feat|fix|docs|test|refactor|perf|ci|build|chore)(\([^()\s]+\))?: \S.*",
        subject,
    ) is not None


def check_grid(path, start, stop, step):
    if step <= 0 or stop < start or (stop - start) % step:
        raise ValueError("bounds must form an inclusive, evenly spaced grid")
    with path.open(newline="") as stream:
        rows = csv.DictReader(stream)
        if "size_bytes" not in (rows.fieldnames or []):
            raise ValueError(f"{path}: missing size_bytes column")
        sizes = {int(row["size_bytes"]) for row in rows}
    missing = sorted(set(range(start, stop + 1, step)) - sizes)
    if missing:
        raise ValueError(f"{path}: missing sizes {missing}")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    commands = cli.add_subparsers(dest="command", required=True)
    commits = commands.add_parser("commits")
    commits.add_argument("revision_range")
    grid = commands.add_parser("grid")
    grid.add_argument("report", type=Path)
    grid.add_argument("--start", type=int, default=0)
    grid.add_argument("--stop", type=int, default=500)
    grid.add_argument("--step", type=int, default=20)
    args = cli.parse_args()
    if args.command == "grid":
        check_grid(args.report, args.start, args.stop, args.step)
        return
    subjects = subprocess.check_output(
        ["git", "log", "--no-merges", "--format=%s", args.revision_range, "--"], text=True
    )
    invalid = [s for s in subjects.splitlines() if not check_subject(s)]
    if invalid:
        raise SystemExit("invalid commit subjects:\n" + "\n".join(invalid))


if __name__ == "__main__":
    main()
