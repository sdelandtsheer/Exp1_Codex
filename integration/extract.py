"""Print the archived headline estimates as a TSV, with no external packages."""
import csv
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
CLAUDE = HERE / "archive/Exp1_Claude/spaceclones/results"
CODEX = HERE.parent / "spaceclones/results"


def rows(path):
    """Read by column name so a changed schema fails visibly."""
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def main():
    """Keep distinct estimands on separate rows. No pooled rate is computed."""
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(["source", "metric", "stratum", "value", "unit", "detail", "file"])

    def emit(path, metric, stratum, value, detail, unit="proportion"):
        source = "Claude" if CLAUDE in path.parents else "Codex"
        out.writerow([source, metric, stratum, value, unit, detail,
                      path.relative_to(HERE.parent).as_posix()])

    path = CLAUDE / "gates/G2.json"
    for r in json.loads(path.read_text())["h2_statistics"]:
        emit(path, "score_rejection", r["platform"], r["rate"], r["interval"])
    path = CODEX / "E3/tables/primary_endpoints.tsv"
    for r in rows(path):
        if abs(int(r["rejections"]) / int(r["tests"]) - float(r["rate"])) > 1e-10:
            raise ValueError(f"Denominator mismatch in {r}")
        emit(path, r["endpoint"] + "_rejection", r["platform"], r["rate"],
             f"{r['rejections']}/{r['tests']} tests, resampling {r['unit']}")

    path = CLAUDE / "gates/G3.json"
    for key, value in zip(["min", "max"], json.loads(path.read_text())["range_by_null"]["N3"]):
        emit(path, "N3_rejection_" + key, "pooled strata", value, "reduced grid")
    path = CODEX / "revision/grid/summary.tsv"
    r, = [x for x in rows(path) if x["method"] == "N3"]
    for key in ["scheduled", "complete", "within_target", "below_broad"]:
        emit(path, "N3_" + key, "platform x scenario", r[key], "reflected shifts", "count")

    path = CLAUDE / "R1/tables/relabel_summary.json"
    r = json.loads(path.read_text())
    for key in ["disc_spot_median", "disc_lesion_median", "fpr_spot", "fpr_lesion", "shuffled_fpr_spot"]:
        emit(path, key, "KP phenotype groups", r[key], "source label, unit unresolved",
             "genes" if key.startswith("disc") else "proportion")

    # Power at an empirical threshold is a different estimand from nominal power.
    path = CLAUDE / "R2/tables/matched_power.tsv"
    for r in rows(path):
        if r["platform"] == "all" and float(r["effect"]) == 0.2 and r["null"] in {"N0z", "N3"}:
            for key in ["fpr_nominal", "power_nominal", "power_matched"]:
                emit(path, key, r["gen"], r[key], r["null"] + " +20% experiment")
    path = CODEX / "revision/remedy/original_power.tsv"
    for r in rows(path):
        if r["scope"] == "size" and float(r["size"]) == 100 and r["null"] == "N3":
            for key in ["fpr", "n0_fpr", "detection", "n0_detection"]:
                emit(path, key, r["support"], r[key], f"N3 vs N0, {r['matched']} masks, nominal")


if __name__ == "__main__":
    main()
