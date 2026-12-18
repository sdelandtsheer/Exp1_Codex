"""Verify source links and manifests offline. --rehash uses cached raw files."""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import sys


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
X = ROOT / "spaceclones"
C = ROOT / "integration/archive/Exp1_Claude/spaceclones"
STUDIES = {"Codex": X, "Claude": C}


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def save(name, rows):
    with (HERE / (name+".tsv")).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT, text=True, encoding="utf-8").strip()


def rel(path):
    return path.relative_to(ROOT).as_posix()


def heads():
    rows = []
    for study, directory in (("Codex", X), ("Claude", C.parent)):
        for line in git("ls-tree", "-rl", "HEAD:"+rel(directory)).splitlines():
            spec, path = line.split("\t", 1)
            mode, kind, oid, size = spec.split()
            require(kind == "blob", f"Unexpected object type {path}")
            rows.append(dict(study=study, path=rel(directory/path), git_blob_sha1=oid,
                             mode=mode, bytes=size))
    return rows


def normalize(text):
    return " ".join(text.split())


def codex_claims():
    doc = (X / "reports/FINAL_MANUSCRIPT.md").read_text(encoding="utf-8")
    pictures = dict(re.findall(r"!\[Figure (\d+)\]\(([^)]+)\)", doc))
    require(len(pictures) == 6, "Unexpected figure count")
    whole = normalize(doc)
    rows = read(X / "reports/revision/claims.tsv")
    require(len(set(r["block"] for r in rows)) == len(rows), "Repeated Codex block")
    for row in rows:
        key = row["block"]
        require(normalize(row["claim"]) in whole, f"Missing manuscript block {key}")
        if row["cells"]:
            for record in json.loads(row["cells"]):
                require(normalize("| "+" | ".join(record)+" |") in whole, f"Table differs at {key}")
        if row["figure"]:
            pic = X / "reports" / pictures[row["figure"]]
            require(pic.is_file(), f"Missing figure {key}")
        paths = [X / "results" / p for p in row["source"].split("|")]
        require(all(p.is_file() for p in paths), f"Missing pointer {key}")
        yield dict(study="Codex", key=key, kind=row["kind"], used_in_paper=True,
                   check="text and sources"+(" and rows" if row["cells"] else "")+
                         (" and figure" if row["figure"] else ""),
                   sources="|".join(rel(p) for p in paths))


def claude_claims():
    templates = "\n".join(p.read_text(encoding="utf-8") for p in sorted((C/"paper/tex").glob("*.tex")))
    inline = re.findall(r"@([A-Za-z0-9_:]+)@", templates)
    keys = {key.removesuffix(":pt") for key in inline}
    used = read(C / "reports/claims_paper.tsv")
    paper = {r["key"]: r["text"] for r in used}
    require(len(paper)==len(used) and set(paper)==keys, "Unbound or duplicate paper keys")
    covered = set()
    for name in ("claims", "claims_revision"):
        for row in read(C / f"reports/{name}.tsv"):
            key = row["claim_id"] if name=="claims" else "r:"+row["key"]
            require(key not in covered, f"Duplicate claim {key}")
            covered.add(key)
            source = row["source"]
            p = (C.parent / "SPACECLONES_PROJECT.md" if source=="SPACECLONES_PROJECT.md section 14"
                 else C / source)
            require(p.is_file(), f"Missing Claude pointer {key}")
            if key in keys:
                require(paper[key] == row["text"], f"Different paper value at {key}")
            yield dict(study="Claude", key=key, kind=name, used_in_paper=key in keys,
                       check="template key, value and source" if key in keys else "source only",
                       sources=rel(p))
    require(keys <= covered, "Paper key missing from source ledgers")


def permissions():
    for study, folder in STUDIES.items():
        for row in read(folder/"results/admission.tsv"):
            yield dict(study=study, **{k: row.get(k,"") for k in (
                "dataset","status","sections","cells","eligible","clones","flags","reason",
                "licence","version","note")}, reuse="local only, no raw redistribution")


def manifests():
    for name, folder, pattern in [("Codex", X/"results/DATA/tables", "*_manifest.tsv"),
                                  ("Claude", C/"results/manifests", "*_MANIFEST.tsv")]:
        for path in sorted(folder.glob(pattern)):
            for row in read(path):
                filename = row.get("name", row.get("file"))
                require(filename == Path(filename).name, "Nested source path")
                require(re.fullmatch("[a-f0-9]{64}", row["sha256"]), "Bad SHA256")
                yield dict(study=name, dataset=path.name.split("_")[0], name=filename,
                           bytes=row.get("size", row.get("bytes")), sha256=row["sha256"],
                           source=row.get("url", row.get("source")), version=row.get("version",""),
                           manifest=rel(path))


def local_inputs():
    """Match only same-named archived inputs in the Codex historical cache."""
    cache = {}
    for row in manifests():
        path = X / "data/raw" / row["dataset"] / row["name"]
        if path not in cache:
            if path.is_file():
                with path.open("rb") as stream:
                    digest = hashlib.file_digest(stream, "sha256").hexdigest()
                cache[path] = (path.stat().st_size, digest)
            else:
                cache[path] = (None, "")
        size, digest = cache[path]
        check = "absent" if size is None else (
            "equal" if size == int(row["bytes"]) and digest == row["sha256"] else "different")
        if row["study"] == "Codex":
            require(check=="equal", f"Absent or changed historical input {row['name']}")
        yield dict(**row, cache_check=check, cache_sha256=digest)


def check_inputs():
    for record, row in zip(read(HERE / "inputs.tsv"), manifests(), strict=True):
        require(all(record[k]==v for k,v in row.items()), "Historical manifest drift")
        if record["cache_check"] == "equal":
            require(record["cache_sha256"]==row["sha256"], "Inconsistent SHA256 check")


def environment():
    codex = (X / "reports/ENVIRONMENT.md").read_text(encoding="utf-8")
    claude = json.loads((C / "results/environment.json").read_text(encoding="utf-8"))
    env = {"Codex": {"platform":codex.splitlines()[2].split()[0],
                     "python":re.search(r"Python ([\d.]+)", codex)[1],
                     "packages":dict(re.findall(r"^    ([\w.-]+)==(\S+)", codex, re.M))},
           "Claude": {k:claude[k] for k in ["platform","python","packages"]}}
    for study, folder in STUDIES.items():
        env[study]["historical_budget"] = json.loads((folder/"state.json").read_text(encoding="utf-8"))["budget"]
        cfg = (folder/"config.yaml").read_text(encoding="utf-8")
        env[study]["seed"] = int(re.search(r"^seed:\s*(\d+)",cfg,re.M)[1])
        tree = rel(folder if study=="Codex" else folder.parent)
        env[study]["git_tree"] = git("rev-parse","HEAD:"+tree)
    packages = ("numpy","scipy","pandas","pyarrow","anndata","h5py","pytest","threadpoolctl")
    env["audit"] = dict(platform=platform.platform(), python=platform.python_version(),
                        git=git("--version"), packages={p: importlib.metadata.version(p) for p in packages},
                        threads={name:os.environ.get(name+"_NUM_THREADS") for name in
                                 ["MKL","OPENBLAS","OMP","NUMEXPR","ARROW"]})
    (HERE/"environment.json").write_text(json.dumps(env, indent=2, sort_keys=True)+"\n", encoding="utf-8")


def run(rehash):
    subprocess.run([sys.executable, "-B", str(HERE.parent/"verify.py")], check=True)
    rows = list(codex_claims()) + list(claude_claims())
    save("claim_checks", rows)
    save("permissions", list(permissions()))
    save("hashes", heads())
    if rehash:
        save("inputs", list(local_inputs()))
        environment()
    check_inputs()
    print("Verified",len(rows),"ledger entries, including",sum(r["used_in_paper"] for r in rows),
          "manuscript entries")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rehash", action="store_true", help="Requires the complete local Codex raw cache")
    run(parser.parse_args().rehash)
