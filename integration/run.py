"""CLI for the joint benchmark. Never runs the historical controllers."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

I = Path(__file__).resolve().parent
ROOT = I.parent
LOCAL = I / "local"
OUT = I / "results"


def hashfile(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def execute(*args):
    print(">", *args, flush=True)
    env = os.environ.copy()
    for name in [
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "OMP_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "NUMBA_NUM_THREADS",
    ]:
        env[name] = "1"
    env.update(
        MPLCONFIGDIR=str(LOCAL / "mpl"), PYTHONIOENCODING="utf-8", PYTHONDONTWRITEBYTECODE="1"
    )
    subprocess.run([sys.executable, *args], cwd=ROOT, env=env, check=True)


def inputs():
    """Fingerprint inputs, code and environment before accepting partial checkpoints."""
    files = [
        I / x
        for x in (
            "moves.py",
            "tissue.py",
            "bank.py",
            "compare.py",
            "analysis.py",
            "probes.py",
            "stress.py",
            "design/specification.md",
            "design/lock.json",
            "design/geo_sha256.tsv",
            "design/environment.txt",
        )
    ]
    hist = ROOT / "spaceclones"
    files += [
        hist / "results/E1/tables/shape_templates.parquet",
        I / "archive/Exp1_Claude/spaceclones/results/E1/tables/shape_templates.parquet",
    ]
    files += list((LOCAL / "geo").glob("GSM*"))
    files += list((hist / "data/processed/D2").glob("*.h5ad"))
    files += list((hist / "data/revision/control").glob("??*.tsv*"))
    for key, _, _, split in json.loads((I / "design/lock.json").read_text())["sections"]:
        if split == "context":
            files.append(hist / "data/processed" / (key + ".h5ad"))
    versions = {str(f.relative_to(ROOT).as_posix()): hashfile(f) for f in files if f.is_file()}
    return dict(python=sys.version.split()[0], sources=versions)


def verify_cache():
    lock = LOCAL / "signature.json"
    new = inputs()
    if lock.exists():
        if new != json.loads(lock.read_text()):
            raise RuntimeError("Input or code changed. Use a fresh checkout for a full replay.")
    else:
        if (LOCAL / "jobs").exists():
            raise RuntimeError("Unversioned cache. Use a fresh checkout.")
        lock.write_text(json.dumps(new, sort_keys=True, indent=2))
    for stage in ["bank", "paired"]:
        for ok in (LOCAL / "jobs").glob("*/*/" + stage + ".ok"):
            path = ok.with_suffix(".json")
            if not path.exists():
                raise RuntimeError(f"Missing checkpoint manifest for {ok}")
            assert all(
                hashfile(ok.parent / name) == value
                for name, value in json.loads(path.read_text()).items()
            )


def benchmark(workers):
    execute("integration/fetch.py")
    verify_cache()
    for stage in ["bank", "compare", "analysis", "probes", "stress"]:
        t = time.monotonic()
        execute(
            "integration/" + stage + ".py",
            *([str(workers)] if stage in ["bank", "compare"] else []),
        )
        with (LOCAL / "elapsed.tsv").open("a") as f:
            f.write(f"{stage}\t{time.monotonic() - t:.3f}\n")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=["audit", "benchmark", "regions", "extensions", "paper", "check", "all"])
    parser.add_argument("--workers", type=int, choices=[1, 2, 3, 4], default=3)
    args = parser.parse_args()
    execute("integration/verify.py")
    if args.stage in ["audit", "all"]:
        execute("integration/audit/reconcile.py")
        execute("integration/audit/provenance.py")
    if args.stage in ["benchmark", "all"]:
        benchmark(args.workers)
    if args.stage in ["regions", "all"]:
        execute("-m", "integration.regions.analysis")
        execute("-m", "integration.regions.figure")
    if args.stage in ["extensions", "all"]:
        execute("integration/fit.py")
        execute("integration/map_data.py")
        execute("-m", "integration.direction.audit")
        execute("-m", "integration.eligibility.audit")
    if args.stage in ["paper", "all"]:
        execute("integration/figures.py")
        execute("integration/paper.py")
    if args.stage in ["check", "paper", "all"]:
        execute("-m", "pytest", "-q", "-p", "no:cacheprovider", "integration/tests")
        execute("integration/check.py")
        execute("integration/verify.py")


if __name__ == "__main__":
    main()
