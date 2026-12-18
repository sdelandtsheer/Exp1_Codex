"""Compare outputs in a separately executed checkout with this release."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess
import pandas as pd

I = Path(__file__).resolve().parent
EXTENSIONS = {"fit.tsv", "fit_summary.tsv", "map.tsv", "omit_training.tsv", "training_range.tsv"}


def outputs():
    for path in sorted((I / "results").glob("*")):
        if path.suffix in {".tsv", ".parquet"}:
            group = "benchmark"
            if path.name in EXTENSIONS:
                group = "extensions"
            if path.name == "report.tsv":
                group = "article"
            yield group, path
    for folder, group in [("regions/tables", "regions"), ("direction", "extensions"),
                          ("eligibility", "extensions")]:
        for path in sorted((I / folder).glob("*")):
            if path.suffix in {".tsv", ".parquet", ".json"}:
                yield group, path
    for name in ["claim_checks.tsv", "reconciliation.tsv", "claude_primary.tsv",
                 "codex_primary.tsv", "claude_templates.tsv", "codex_templates.tsv",
                 "claude_calibration.tsv", "permissions.tsv", "hashes.tsv"]:
        yield "audit", I / "audit" / name
    for path in sorted((I / "figures").rglob("*")):
        if path.suffix in {".pdf", ".svg", ".png", ".csv"}:
            yield "illustrations", path
    for name in ["SPACECLONES.pdf", "SPACECLONES.docx", "SPACECLONES.md",
                 "claims.tsv", "bibliography.tsv", "Additional_file_1.zip"]:
        yield "article", I / "paper" / name


def digest(b):
    return hashlib.sha256(b).hexdigest()


def compare(path, other, root):
    a, b = path.read_bytes(), other.read_bytes()
    if a == b:
        return "identical"
    if path.suffix in {".tsv", ".csv", ".md", ".json", ".svg"}:
        if a.replace(b"\r\n", b"\n") == b.replace(b"\r\n", b"\n"):
            return "line endings"
    if path.name == "run.json":
        left, right = json.loads(a), json.loads(b)
        for key in left["inputs"]:
            x, y = left["inputs"][key], right["inputs"][key]
            if x != y:
                p, q = (I.parent / key).read_bytes(), (root / key).read_bytes()
                assert digest(p) == x and digest(q) == y, key
                assert p.replace(b"\r\n", b"\n") == q.replace(b"\r\n", b"\n"), key
                right["inputs"][key] = x
        assert left == right, path
        return "input line endings"
    if path.suffix in {".tsv", ".csv", ".parquet"}:
        def read(p):
            if p.suffix == ".parquet":
                return pd.read_parquet(p)
            return pd.read_csv(p, sep="\t" if p.suffix == ".tsv" else ",", float_precision="round_trip")
        pd.testing.assert_frame_equal(read(path), read(other), check_exact=False,
                                      rtol=1e-12, atol=1e-12)
        return "numeric tolerance"
    raise ValueError(f"Different binary or document: {path} {digest(a)} {digest(b)}")


def commit(path):
    return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=path, text=True).strip()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkout", type=Path, help="Root of the executed clone")
    parser.add_argument("--release", type=Path, help="Optional second clone for post-review checks and rendering")
    parser.add_argument("--save", action="store_true", help="Write the comparison manifest")
    args = parser.parse_args()
    core = args.checkout.resolve()
    release = (args.release or core).resolve()
    for path in {core, release}:
        if path == I.parent or not (path / ".git").exists():
            raise ValueError("Supply the root of an independent Git checkout")
    versions = {p: commit(p) for p in {core, release}}
    rows = []
    for group, path in outputs():
        other = core if group in {"benchmark", "regions"} else release
        rel = path.relative_to(I.parent)
        result = compare(path, other / rel, other)
        rows.append(dict(group=group, path=rel.as_posix(), checkout=versions[other], comparison=result,
                         sha256=digest(path.read_bytes()), replay_sha256=digest((other / rel).read_bytes())))
    print(Counter((r["group"], r["comparison"]) for r in rows))
    if args.save:
        pd.DataFrame(rows).to_csv(I / "review/replay.tsv", sep="\t", index=False, lineterminator="\n")


if __name__ == "__main__":
    main()
