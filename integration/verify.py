"""Check both historical studies offline, from anywhere in a Git checkout."""
import csv
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SOURCE = "cd5f877a9f4eb8dd467c49edda99f14f65b88fe3"
SOURCE_TREE = "dc2a690057f09782bc81303c7257f116d927a8a3"
BASE = "58df721e4892d6c7ae393fa94595c2ad9195dd3d"
ARCHIVE = "integration/archive/Exp1_Claude"


def git(*args):
    """Read Git objects directly so Windows line endings don't affect hashes."""
    return subprocess.check_output(["git", *args], cwd=ROOT, text=True).strip()


def main():
    """Compare every committed path, mode, size and object ID with the frozen list."""
    with (HERE / "claude.tsv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    expected = {r["path"]: (r["mode"], r["git_blob_sha1"], int(r["bytes"])) for r in rows}
    actual = {}
    for line in git("ls-tree", "-rl", "HEAD:" + ARCHIVE).splitlines():
        details, path = line.split("\t", 1)
        mode, kind, oid, size = details.split()
        actual[path] = (mode, oid, int(size))
    bad = sorted(p for p in actual.keys() | expected.keys() if actual.get(p) != expected.get(p))
    if bad or len(rows) != len(expected) or git("rev-parse", "HEAD:" + ARCHIVE) != SOURCE_TREE:
        raise SystemExit(f"Archive differs from {SOURCE} at {bad} or manifest/tree mismatch")
    # Use a fixed tree ID so a shallow clone can still verify the Codex baseline.
    if git("rev-parse", "HEAD:spaceclones") != "f6fcb843eedb020309376697bbfc3f0ac2f50887":
        raise SystemExit(f"Historical Codex study differs from {BASE}")
    if git("status", "--porcelain", "--untracked-files=all", "--", ARCHIVE, "spaceclones",
           "integration/claude.tsv"):
        raise SystemExit("Local changes in a protected path. Inspect git status.")
    print(f"Verified {len(rows)} Claude files, {sum(x[2] for x in actual.values())} bytes and Codex study tree.")


if __name__ == "__main__":
    main()
