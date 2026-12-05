"""Verify the published scorecard against the blinded grader and probe artifacts."""
import csv
import hashlib
import json
from pathlib import Path
from statistics import median
import tarfile


def verify(directory):
    result = json.loads((directory / "results.json").read_text())
    for filename, expected in [
        ("preregistration.json", result["preregistration_sha256"]),
        ("evidence.tar.gz", result["evidence_sha256"]),
        ("baselines.bundle", result["baselines_bundle_sha256"]),
    ]:
        if hashlib.sha256((directory / filename).read_bytes()).hexdigest() != expected:
            raise ValueError(f"checksum differs for {filename}")

    access = {r["worker"]: r for r in json.loads((directory / "access.json").read_text())}
    with (directory / "scorecard.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    scores = {condition: [] for condition in ("C", "B", "A")}
    if len({r["run"] for r in rows}) != 9 or len({r["blind_id"] for r in rows}) != 9:
        raise ValueError("expected nine independent runs and blind identifiers")
    with tarfile.open(directory / "evidence.tar.gz") as evidence:
        verdicts = {
            row["id"]: row
            for row in json.load(evidence.extractfile("evidence/judge.json"))["scores"]
        }
        for row in rows:
            label, blind = row["condition"], row["blind_id"]
            trial = access[row["run"]]
            if (trial["common_tree"], trial["condition"], trial["blind_id"]) != (
                result["common_tree"], label, blind
            ):
                raise ValueError(f"fixture mismatch for {blind}")
            if (trial["injected_full"], trial["injected_domain"]) != (label == "A", label == "B"):
                raise ValueError(f"unexpected treatment in {blind}")
            if trial["skills_catalog_entries"] or trial["repo_file_opens"]["SKILL.md"]:
                raise ValueError(f"unexpected skills in {blind}")
            probe_path = f"evidence/blind/{blind}/probe-results.json"
            points = json.load(evidence.extractfile(probe_path))
            if len(points) != 8:
                raise ValueError(f"expected eight probes for {blind}")
            points.update({key: verdicts[blind][key] for key in ("domain", "documentation")})
            if any(v not in (0, 1) or v != int(row[k]) for k, v in points.items()):
                raise ValueError(f"criterion mismatch for {blind}")
            total = sum(points.values())
            if total != int(row["total"]):
                raise ValueError(f"incorrect score for {blind}")
            scores[label].append(total)
    if any(len(group) != 3 for group in scores.values()):
        raise ValueError("expected three runs per condition")
    winner = "C"
    for larger in ("B", "A"):
        if median(scores[larger]) >= median(scores[winner]) + 2:
            winner = larger
    if result["selected"] != winner:
        raise ValueError("selection violates the preregistered rule")
    return winner


if __name__ == "__main__":
    print(f"Verified nine scores; selected {verify(Path(__file__).resolve().parent)}.")
