"""Build the journal edition from archived results or replay its follow-ups."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys

from check_article import check

ROOT = Path(__file__).resolve().parents[1]
MODULES = ("revisit_control", "revisit_fidelity", "revisit_remedy", "revisit_grid",
           "revisit_scores", "revisit_shapes", "revisit_selection", "revisit_known_law")
BANNED = ("codex", "chatgpt", "openai")


def checksum(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def frozen():
    paths = [ROOT / "config.yaml", ROOT / "results/assessment.json",
             *sorted((ROOT / "results/gates").glob("G*.json"))]
    return {f.relative_to(ROOT).as_posix(): checksum(f) for f in paths}


def audit_text(text, ledger, results):
    """Audit the published text independently of the in-memory manuscript."""
    abstract = text.split("## Abstract\n", 1)[1].split("\n\nKeywords", 1)[0]
    words = len(abstract.replace("### ", "").split())
    if not 0 < words <= 200 or not all(f"### {h}\n" in abstract for h in
                                       ["Background", "Results", "Conclusions"]):
        raise ValueError("Invalid structured abstract")
    with ledger.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    claims = [b for b in text.strip().split("\n\n") if not b.startswith(("#", "![", "|"))]
    if claims != [r["claim"] for r in rows]:
        raise ValueError("Missing or orphaned claim")
    for row in rows:
        if not row["row"] or not all((results / path).is_file() for path in row["source"].split("|")):
            raise ValueError(f"Missing evidence at {row['block']}")
        if row["cells"]:
            cells = json.loads(row["cells"])
            if not all("| " + " | ".join(x) + " |" in text for x in cells):
                raise ValueError(f"Wrong table contents at {row['block']}")
    body, refs = text.split("\n## References\n")
    cited = {int(i) for group in re.findall(r"\[([\d, ]+)\]", body) for i in group.split(",")}
    numbers = list(map(int, re.findall(r"^\[(\d+)\]", refs, re.M)))
    if set(numbers) != cited or numbers != list(range(1, len(cited)+1)):
        raise ValueError("Unmatched citations")
    for kind in ("Table", "Figure"):
        ids = re.findall(rf"^{kind} (\d+)\.", body, re.M)
        prose = "\n".join(l for l in body.splitlines() if not l.startswith(("!", "Table ", "Figure ")))
        if not ids or any(f"{kind} {i}" not in prose for i in ids):
            raise ValueError(f"Missing {kind} cross-reference")
    return dict(abstract_words=words, claims=len(rows), references=len(numbers))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--analyses", action="store_true",
                        help="rerun follow-ups after the primary run, needs processed data and public source caches or network")
    parser.add_argument("--proofs", action="store_true", help="also save page proofs in data/journal-proofs")
    parser.add_argument("--check-only", action="store_true", help="check the existing article without rebuilding")
    opts = parser.parse_args()
    if opts.check_only and (opts.analyses or opts.proofs):
        parser.error("--check-only cannot be combined with rebuild options")
    original = frozen()
    if not opts.check_only:
        env = dict(os.environ, PYTHONPATH=str(ROOT/"src"), OPENBLAS_NUM_THREADS="1",
                   MKL_NUM_THREADS="1", OMP_NUM_THREADS="1", PYTHONUNBUFFERED="1")
        modules = (MODULES if opts.analyses else ()) + ("journal_figures", "journal")
        for module in modules:
            print(f"Running {module}", flush=True)
            args = [sys.executable, "-m", "spaceclones." + module]
            if module == "journal" and opts.proofs:
                args.append("--proofs")
            subprocess.run(args, cwd=ROOT, env=env, check=True)
    if frozen() != original:
        raise RuntimeError("The original design or decisions changed during revision")
    target = ROOT / "reports/FINAL_MANUSCRIPT"
    status = check(target.with_suffix(".pdf"), target.with_suffix(".docx"), banned=BANNED)
    text = target.with_suffix(".md").read_text(encoding="utf-8")
    if any(term in text.casefold() for term in BANNED) or "### Use of artificial intelligence" not in text:
        raise ValueError("Check anonymous text and disclosure")
    status.update(audit_text(text, ROOT/"reports/revision/claims.tsv", ROOT/"results"))
    status["frozen"] = original
    status["files"] = {p.relative_to(ROOT).as_posix(): checksum(p) for p in
                       [target.with_suffix("." + ext) for ext in ("pdf", "docx", "md")] +
                       [ROOT/"reports/revision/claims.tsv"]}
    print(json.dumps(status, indent=2))
    if not opts.check_only:
        (ROOT/"results/revision/article.json").write_text(json.dumps(status, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
