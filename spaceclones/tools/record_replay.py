"""Record the clean primary replay and update the nine protocol criteria."""
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys

from replay_compare import compare

ROOT = Path(__file__).resolve().parents[1]


def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def write(path, obj):
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def raw_manifest(checkout):
    """Repeat the hash check, independent of the input staging helper."""
    inventory = []
    for path in sorted((ROOT/"data/raw").glob("*/MANIFEST.tsv")):
        dest = checkout / "data/raw" / path.parent.name
        with path.open(encoding="utf-8-sig", newline="") as stream:
            files = list(csv.DictReader(stream, delimiter="\t"))
        n = 0
        for record in files:
            name = record["name"]
            if Path(name).name != name or ":" in name or name in (".", ".."):
                raise ValueError("Invalid input name")
            item = dest/name
            with item.open("rb") as f:
                digest = hashlib.file_digest(f, "sha256").hexdigest()
            if digest != record["sha256"] or item.stat().st_size != int(record["size"]):
                raise ValueError(f"Different content in staged file {name}")
            n += item.stat().st_size
        inventory.append(dict(dataset=path.parent.name, files=len(files), bytes=n))
    if not inventory:
        raise ValueError("No manifests")
    return inventory


def assess(root, ok):
    results = root/"results"
    before = read(results/"assessment.json")
    criteria = dict(before["criteria"])
    from pandas import read_csv
    # Keep the eligibility conditions of the original experiments. Extra
    # regional tests and an alternative reading of S26 cannot replace them.
    gate = read(results/"revision/remedy/original_gate.json")
    criteria["Remedy"] = gate["null_quality"] == "calibrated" and gate["too_conservative"] is False
    criteria["Positive control"] = bool(read_csv(
        results/"E6/tables/retention.tsv", sep="\t").retention.notna().any())
    criteria["Re-analysis"] = bool(read_csv(
        results/"E5/tables/fidelity.tsv", sep="\t").fidelity.eq("ok").any())
    criteria["Reproducible"] = bool(ok)
    n = sum(criteria.values())
    rating = ("Draft suitable for submission after hand-over checks" if n >= 7 else
              "Draft needs additional analyses" if n >= 4 else "Technical report")
    return dict(criteria=criteria, score=n, rating=rating, previous=before,
                changed=[key for key, value in criteria.items() if value != before["criteria"][key]],
                source="SPACECLONES_PROJECT.md section 12.6", original_gates_changed=False)


def record(checkout, exit_code, passed, warnings):
    if checkout.samefile(ROOT) or passed < 1:
        raise ValueError("Require separate checkout and an observed test count")
    version = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=checkout, text=True).strip()
    if not version.startswith("a412836"):
        raise ValueError("Not the documented replay revision")
    out = ROOT/"results/revision/rebuild"
    out.mkdir(exist_ok=True, parents=True)
    table = compare(ROOT, checkout)
    table.to_csv(out/"comparison.tsv", sep="\t", index=False)
    base, replay = (read(d/"state.json") for d in [ROOT, checkout])
    def statuses(state):
        return {key: step["status"] for key, step in state["steps"].items()}
    stages = statuses(base) == statuses(replay)
    decisions = all(base[k] == replay[k] for k in ("outcome", "direction", "route", "verdicts"))
    inputs = raw_manifest(checkout)
    runner = "make all via tools/windows/make.cmd and read_makefile.py"
    ok = exit_code == 0 and table.agreement.all() and stages and decisions
    info = dict(verified=bool(ok), commit=version, protocol=base["protocol_version"],
                runner=runner, make_exit=exit_code, pytest_passed=passed, pytest_warnings=warnings,
                python=sys.version.split()[0], system=platform.system(), existing_environment=True,
                raw_manifest=inputs, raw_files=sum(x["files"] for x in inputs),
                raw_bytes=sum(x["bytes"] for x in inputs), comparison_rows=len(table),
                agreement=int(table.agreement.sum()), stages_match=stages, decisions_match=decisions,
                stages=statuses(replay), outcome=replay.get("outcome"), verdicts=replay.get("verdicts"),
                started=replay["started"], last_stage_update=replay["updated"],
                recorded=datetime.now(timezone.utc).isoformat())
    write(out/"verification.json", info)
    write(ROOT/"results/revision/assessment.json", assess(ROOT, ok))
    print(json.dumps(info, indent=2))
    if not ok:
        raise SystemExit("Replay has unresolved differences")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkout", type=Path)
    parser.add_argument("--make-exit", type=int, required=True)
    parser.add_argument("--passed", type=int, required=True)
    parser.add_argument("--warnings", type=int, required=True)
    args = parser.parse_args()
    record(args.checkout.resolve(), args.make_exit, args.passed, args.warnings)
