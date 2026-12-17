"""Post hoc tissue control, independent of the frozen SPACECLONES gates.

Run from the project directory with PYTHONPATH=src and
python -m spaceclones.revisit_control. Only public processed tables and
metadata are used. No input is read from the original pipeline's scratch area.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path
import stat
import time
import traceback
from urllib import request

import h5py
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist


ROOT = Path(__file__).resolve().parents[2]
REVISION = "85df7411b987a7dec3feff9718b869a7a82091ec"
REPO = "almaan/HER2st"
GENES = ("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM")
STROMA = "connective tissue"
CANCER = "invasive cancer"
ALPHA, SEED, BOOTSTRAPS, SCALE = .05, 20261215, 2000, 10000
GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc="
PLAN = "reports/revision/control_design.md"


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def write_json(path, content):
    temp = path.with_suffix(".tmp")
    temp.write_text(json.dumps(content, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
                    encoding="utf-8")
    temp.replace(path)


def table(path, rows):
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False, float_format="%.12g")


def redact_home(message):
    """Keep local user directory names out of the public record."""
    for path in (str(Path.home()), str(Path.home()).replace("\\", "\\\\")):
        message = message.replace(path, "<HOME>")
    return message


class Sources:
    """Local content cache, separate from the protocol's read-only data."""

    def __init__(self, root, out):
        self.root, self.out = root, out
        self.cache = root / "data/revision/control"
        self.cache.mkdir(parents=True, exist_ok=True)
        self.pin = out / "sources.tsv"
        self.sources = {}
        if self.pin.is_file():
            saved = pd.read_csv(self.pin, sep="\t", keep_default_na=False)
            self.sources = {r["name"]: r for r in saved.to_dict("records")}

    def record(self, path, url, version, expected=None):
        sha = digest(path)
        if expected and sha != expected:
            raise ValueError(f"Original file failed SHA-256 verification: {path.name}")
        old = self.sources.get(path.name)
        if old is not None and (sha != old["sha256"] or old["url"] != url):
            raise ValueError(f"Provenance mismatch: {path.name}")
        self.sources[path.name] = dict(name=path.name, url=url, version=version,
                                       bytes=path.stat().st_size, sha256=sha)
        table(self.pin, [self.sources[k] for k in sorted(self.sources)])
        return path

    def original(self, dataset, suffix, prefix=""):
        folder = self.root / "data/raw" / dataset
        with (folder / "MANIFEST.tsv").open(encoding="utf-8") as f:
            row, = [r for r in csv.DictReader(f, delimiter="\t")
                    if r["name"].startswith(prefix) and r["name"].endswith(suffix)]
        return self.record(folder / row["name"], row["url"], row["version"], row["sha256"])

    def fetch(self, url, name, version, entry=None):
        if Path(name).name != name or not url.startswith((
                "https://raw.githubusercontent.com/almaan/HER2st/",
                "https://api.github.com/repos/almaan/HER2st/", GEO)):
            raise ValueError("Unrecognised location")
        dest = self.cache / name
        if not dest.exists():
            for attempt, delay in enumerate((0, 300, 1200, 3600), start=1):
                if delay:
                    time.sleep(delay)
                try:
                    if url.startswith(GEO):
                        time.sleep(.36)
                    with request.urlopen(url, timeout=60) as response:
                        raw = response.read(10_000_001)
                    if len(raw) > 10_000_000:
                        raise ValueError("Public metadata or table exceeded safety cap")
                    if entry is not None:
                        git = hashlib.sha1(f"blob {len(raw)}\0".encode() + raw, usedforsecurity=False)
                        if len(raw) != entry["size"] or git.hexdigest() != entry["sha"]:
                            raise ValueError(f"Git tree mismatch for {name}")
                    if url.startswith(GEO) and not raw.startswith((b"^SAMPLE =", b"^SERIES =")):
                        raise ValueError("Unexpected GEO response")
                    old = self.sources.get(name)
                    if old is not None and old["sha256"] != hashlib.sha256(raw).hexdigest():
                        raise ValueError(f"Changed snapshot for {name}")
                    with dest.open("xb") as f:
                        f.write(raw)
                    dest.chmod(stat.S_IREAD)
                    break
                except OSError:
                    (self.out / f"download-{name}-{attempt}.log").write_text(
                        redact_home(traceback.format_exc()), encoding="utf-8")
                    if dest.exists():
                        # A concurrent reader may have filled the cache during backoff.
                        break
                    if attempt == 4:
                        raise
        return self.record(dest, url, version)

    def geo(self, accession):
        url = GEO + accession + "&targ=self&form=text&view=brief"
        path = self.fetch(url, accession + ".txt", accession)
        records = {}
        for line in path.read_text(encoding="utf-8").splitlines():
            if line.startswith("!") and " = " in line:
                name, value = line[1:].split(" = ", 1)
                records.setdefault(name, []).append(value)
        return records

    def pairs(self):
        tree_url = f"https://api.github.com/repos/{REPO}/git/trees/{REVISION}?recursive=1"
        listing = self.fetch(tree_url, "her2_tree.json", REVISION)
        release = json.loads(listing.read_text(encoding="utf-8"))
        if release["truncated"] or release["sha"] != REVISION:
            raise ValueError("Unverified tree")
        entries = {item["path"]: item for item in release["tree"] if item["type"] == "blob"}
        pairs = {}
        for patient in "ABCDEFGH":
            prefix = "data/ST-pat/lbl/" + patient
            labels, = [p for p in entries if p.startswith(prefix)
                       and p.endswith("_labeled_coordinates.tsv")
                       and "data/ST-cnts/" + Path(p).name.split("_")[0] + ".tsv.gz" in entries]
            section = Path(labels).name.split("_")[0]
            counts = "data/ST-cnts/" + section + ".tsv.gz"
            files = []
            for key in (labels, counts):
                url = f"https://raw.githubusercontent.com/{REPO}/{REVISION}/{key}"
                files.append(self.fetch(url, Path(key).name, REVISION, entries[key]))
            pairs[section] = files
        return pairs


def audit(src):
    """Check study design without using either candidate's RNA as an endpoint."""
    meta = src.geo("GSE309537")
    ref = src.geo("GSM9268843")
    lines = ref["Sample_source_name_ch1"]
    listing = pd.read_csv(src.original("D5", "GSE309537_filelist.txt"), sep="\t")
    h5 = listing.Name[listing.Name.str.contains("xenograft.*h5$", case=False)].tolist()
    spatial_files = pd.read_csv(src.original("D5", "GSE309560_filelist.txt"), sep="\t")
    xenograft = spatial_files.Name[spatial_files.Name.str.contains("xenograft", case=False)]
    spatial = src.original("D5", "Mouse_xenograft_spatial.h5ad")
    with h5py.File(spatial, "r") as f:
        keys = sorted(f["obs"].keys())
    d6 = src.geo("GSE193460")
    if len(set(d6["Series_sample_id"])) != len(d6["Series_sample_id"]):
        raise ValueError("Repeated GEO accession")
    counts = []
    for accession in d6["Series_sample_id"]:
        raw = src.original("D6", "_spot_annotation.csv.gz", prefix=accession + "_")
        pos = src.original("D6", "_tissue_positions_list.csv.gz", prefix=accession + "_")
        obs = pd.read_csv(raw)
        grid = pd.read_csv(pos, header=None)
        if (grid.shape[1] != 6 or not grid[0].is_unique or not obs.barcode.is_unique
                or not obs.barcode.isin(grid[0]).all()):
            raise ValueError("Unexpected coordinate schema or ambiguous spot identifier")
        tumour = obs[obs.kmeans == "tumor"]
        usable = tumour[tumour.phenotypes.notna() & tumour.phenotypes.ne("periphery")]
        cross = pd.crosstab(usable.leiden_clusters, usable.phenotypes)
        unique = (cross.gt(0).sum(axis=0).eq(1).all() and cross.gt(0).sum(axis=1).eq(1).all()
                  and int(cross.to_numpy().sum()) == len(usable))
        counts.append(dict(section=accession, eligible=len(tumour), annotated=len(usable),
                           annotation_fields=obs.columns.tolist(), position_rows=len(grid),
                           one_to_one_with_leiden=bool(unique), labels=sorted(usable.phenotypes.unique())))
    info = dict(D5=dict(samples=meta["Series_sample_id"], expression_matrices=h5,
                        reference_sample="GSM9268843", source_names=lines, spatial_obs=keys,
                        spatial_files=xenograft.tolist(),
                        result="not_evaluable", reason="Combined reference, no separate line samples"),
                D6=dict(sections=counts, admission_minimum=1000, result="not_evaluable",
                        reason="Size exclusion and no unambiguous per-lesion control identity"),
                sources=dict(D5=GEO+"GSE309537", D6=GEO+"GSE193460",
                             D6_label_interpretation="https://pmc.ncbi.nlm.nih.gov/articles/PMC8992964/"))
    if (spatial.name not in xenograft.values or len(h5) != 1
            or not all(t in " ".join(lines) for t in ("SW1990", "Capan-2"))
            or not counts or any(c["eligible"] >= 1000 or not c["one_to_one_with_leiden"] for c in counts)):
        raise ValueError("Metadata differ from the design audit. Re-evaluate the independent label criterion.")
    write_json(src.out / "protocol_audit.json", info)
    return info


def read_counts(path):
    """Keep only whole-library totals and marker-panel sums for each grid point."""
    records = []
    with gzip.open(path, "rt", encoding="utf-8") as f:
        header = next(f).rstrip("\r\n").split("\t")[1:]
        if not all(header.count(g) == 1 for g in GENES):
            raise ValueError(f"{path.name} lacks an unambiguous full panel")
        cols = [header.index(g) for g in GENES]
        for line in f:
            spot, values = line.rstrip("\r\n").split("\t", 1)
            counts = np.fromstring(values, sep="\t", dtype=float)
            if len(counts) != len(header) or not np.isfinite(counts).all() or counts.min() < 0:
                raise ValueError("Invalid count row")
            ix, iy = map(int, spot.split("x"))
            records.append(dict(ix=ix, iy=iy, total=counts.sum(), markers=counts[cols].sum()))
    return pd.DataFrame(records)


def pair_regions(stroma, cancer):
    """Match neighbouring grid points without reuse, with unit or diagonal edges."""
    if not len(stroma) or not len(cancer):
        return np.array([], int), np.array([], int)
    distances = cdist(stroma, cancer)
    # This penalty exceeds all feasible edge lengths combined.
    feasible = distances <= math.sqrt(2)
    penalty = 2 * (1 + min(distances.shape))
    i, j = linear_sum_assignment(np.where(feasible, distances, penalty))
    keep = feasible[i, j]
    return i[keep], j[keep]


def measure(section, labels, counts):
    n_labels = len(labels)
    labels = labels.dropna(subset=["x", "y"]).copy()
    labels[["ix", "iy"]] = np.rint(labels[["x", "y"]]).astype(int)
    coords = ["ix", "iy"]
    joined = labels.merge(counts, on=coords, how="outer", validate="one_to_one", indicator=True)
    data = joined[joined._merge.eq("both") & joined.total.gt(0)].sort_values(coords)
    a = data[data.label == STROMA]
    b = data[data.label == CANCER]
    i, j = pair_regions(a[coords].to_numpy(), b[coords].to_numpy())
    profile = dict(patient=section[0], section=section, labelled_spots=n_labels,
                   missing_coordinates=n_labels-len(labels),
                   count_spots=len(counts), missing_counts=int((joined._merge == "left_only").sum()),
                   unlabelled=int((joined._merge == "right_only").sum()),
                   zero_library=int(joined.total.eq(0).sum()), paired_spots=len(i))
    comparisons = []
    for name, g1, g2 in (("primary", a, b), ("adjacent", a.iloc[i], b.iloc[j])):
        item = dict(patient=section[0], section=section, endpoint=name)
        for group, df in (("connective", g1), ("invasive", g2)):
            item[f"{group}_spots"] = len(df)
            item[f"{group}_panel"] = df.markers.sum()
            item[f"{group}_total"] = df.total.sum()
            item[f"{group}_score"] = SCALE * df.markers.sum()/df.total.sum() if len(df) else np.nan
        item["difference"] = item["connective_score"] - item["invasive_score"]
        item["status"] = "included" if len(g1) and len(g2) else (
            "missing_region" if name == "primary" else "no_adjacent_pair")
        comparisons.append(item)
    return profile, comparisons


def null_check(values):
    """Conditional size under the known exchangeable-sign reference.

    All assignments are included. Count ties with the observed absolute
    statistic, allowing only for floating point summation precision.
    """
    x = np.asarray(values, dtype=float)
    if not 1 <= len(x) <= 16 or x.ndim != 1 or not np.isfinite(x).all():
        raise ValueError("Expected finite independent patient contrasts")
    signs = np.array(list(itertools.product((-1, 1), repeat=len(x))))
    statistic = (signs * abs(x)).mean(axis=1)
    tol = 32 * np.finfo(float).eps * max(abs(x).max(), 1.)
    ordered = np.sort(abs(statistic))
    ge = len(signs) - np.searchsorted(ordered, abs(statistic)-tol, side="left")
    p = ge / len(signs)
    return pd.DataFrame(dict(assignment=np.arange(len(signs)), mean=statistic, two_sided_p=p,
                             reject=p <= ALPHA))


def inference(values, null, seed):
    """Equal patient weight with an exact conditional p-value and bootstrap CI."""
    x = np.asarray(values, dtype=float)
    size = null.reject.mean()
    if size > ALPHA:
        raise RuntimeError("Null calibration failed")
    estimate = x.mean()
    tol = 32 * np.finfo(float).eps * max(abs(x).max(), 1.)
    p = (abs(null["mean"]) >= abs(estimate)-tol).mean()
    rng = np.random.default_rng(seed)
    lo, hi = np.quantile(rng.choice(x, size=(BOOTSTRAPS, len(x))).mean(axis=1), [.025, .975])
    return dict(patients=len(x), positive=int((x > 0).sum()), mean=float(estimate),
                low=float(lo), high=float(hi), two_sided_p=float(p),
                assignments=len(null), null_rejections=int(null.reject.sum()), null_size=float(size))


def analyse(comparisons, out):
    records = pd.DataFrame(comparisons)
    table(out / "patient_contrasts.tsv", records)
    checks = []
    summary = {}
    leave_out = []
    for endpoint in ("primary", "adjacent"):
        frame = records[(records.endpoint == endpoint) & (records.status == "included")]
        if not len(frame):
            summary[endpoint] = dict(patients=0, decision="not_evaluable")
            continue
        if not frame.patient.is_unique:
            raise ValueError("Repeated patient in sign assignment")
        differences = frame.difference.to_numpy()
        null = null_check(differences)
        checks.append(null.assign(endpoint=endpoint))
        result = inference(differences, null, SEED)
        result.update(connective_spots=int(frame.connective_spots.sum()),
                      invasive_spots=int(frame.invasive_spots.sum()),
                      mean_connective=float(frame.connective_score.mean()),
                      mean_invasive=float(frame.invasive_score.mean()))
        if endpoint == "primary":
            result["decision"] = ("detected" if result["mean"] > 0 and result["two_sided_p"] <= ALPHA
                                  else "not_detected")
            for patient in frame.patient:
                leave_out.append(dict(patient_omitted=patient,
                                      mean=frame.loc[frame.patient.ne(patient), "difference"].mean()))
        else:
            result["decision"] = "descriptive"
        summary[endpoint] = result
    if checks:
        table(out / "conditional_null.tsv", pd.concat(checks, ignore_index=True))
    table(out / "leave_one_out.tsv", leave_out)
    return summary


def validate(files, out, summary):
    """Rebuild pooled counts and the sign test with independent implementations."""
    primary = pd.read_csv(out / "patient_contrasts.tsv", sep="\t")
    primary = primary[primary.endpoint.eq("primary")].set_index("section")
    checked, contrasts = [], []
    for section, (labels, counts) in files.items():
        with labels.open(encoding="utf-8") as handle:
            regions = {}
            for record in csv.DictReader(handle, delimiter="\t"):
                if record["label"] not in (STROMA, CANCER):
                    continue
                if record["x"] in ("NA", "", "NaN") or record["y"] in ("NA", "", "NaN"):
                    continue
                key = "x".join(str(round(float(record[c]))) for c in ("x", "y"))
                regions[key] = record["label"]
        totals = {STROMA: [0, 0, 0], CANCER: [0, 0, 0]}
        with gzip.open(counts, "rt", encoding="utf-8") as handle:
            rows = csv.reader(handle, delimiter="\t")
            panel = [j for j, g in enumerate(next(rows)) if g in GENES]
            for row in rows:
                region = regions.get(row[0])
                if region is None:
                    continue
                library = math.fsum(map(float, row[1:]))
                if library:
                    totals[region][0] += 1
                    totals[region][1] += math.fsum(float(row[j]) for j in panel)
                    totals[region][2] += library
        scores = []
        for region, prefix in ((STROMA, "connective"), (CANCER, "invasive")):
            expected = primary.loc[section, [prefix+"_"+field for field in ("spots", "panel", "total")]]
            if not np.allclose(expected.to_numpy(float), totals[region], atol=1e-8, rtol=1e-11):
                raise ValueError(f"Independent count reconstruction failed in {section}")
            _, hits, total = totals[region]
            if total:
                scores.append(hits * SCALE / total)
        if len(scores) == 2:
            contrasts.append(scores[0] - scores[1])
        checked.append(section)
    if not contrasts:
        return dict(sections=checked, observed_p=None)
    observed = abs(math.fsum(contrasts))
    magnitudes = []
    for assignment in range(2 ** len(contrasts)):
        signed = [v if assignment & (1 << i) else -v for i, v in enumerate(contrasts)]
        magnitudes.append(abs(math.fsum(signed)))
    p = sum(z >= observed for z in magnitudes) / len(magnitudes)
    if p != summary["primary"]["two_sided_p"]:
        raise ValueError("Independent sign test failed")
    return dict(sections=checked, primary_regions_verified=2*len(checked), observed_p=p,
                primary_spots=sum(primary.connective_spots)+sum(primary.invasive_spots),
                method="Independent CSV and library summation, exhaustive bitwise sign enumeration")


def plot(out, summary):
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D

    data = pd.read_csv(out / "patient_contrasts.tsv", sep="\t")
    primary = data[data.endpoint.eq("primary")]
    patients = list(primary.patient)
    fig = Figure(figsize=(10.7, 5.2), layout="constrained")
    left, right = fig.subplots(1, 2, sharey=True)
    navy, blue, warm = "#153451", "#136e85", "#a14c23"
    fig.suptitle("Stromal marker expression in independently annotated breast tumour regions",
                 weight="bold", color=navy, fontsize=14)
    right.axvline(0, color="#8597a8", lw=1.1, ls="--", zorder=1)
    for i, patient in enumerate(patients):
        row = primary[primary.patient.eq(patient)].iloc[0]
        left.plot([row.invasive_score, row.connective_score], [i, i], lw=1.4, color="#9bafbf")
        left.plot(row.invasive_score, i, marker="s", markersize=6, color=warm)
        left.plot(row.connective_score, i, marker="o", markersize=7, color=blue)
        for endpoint, offset, mark, colour in (("primary", -.12, "o", blue),
                                                ("adjacent", .12, "D", navy)):
            part = data[data.patient.eq(patient) & data.endpoint.eq(endpoint)]
            right.plot(part.difference.iloc[0], i+offset, marker=mark,
                       color=colour, ms=6, mfc="white" if offset > 0 else colour)
    for endpoint, offset, mark, colour in (("primary", -.12, "o", blue), ("adjacent", .12, "D", navy)):
        r = summary[endpoint]
        if r["patients"]:
            y = len(patients) + .4 + offset
            right.hlines(y, r["low"], r["high"], lw=2, color=colour)
            right.plot(r["mean"], y, marker=mark, ms=6, color=colour, mfc="white" if offset>0 else colour)
    for axis in (left, right):
        axis.spines[["top", "right", "left"]].set_visible(False)
        axis.tick_params(axis="y", length=0)
        axis.set_axisbelow(True)
        axis.grid(axis="x", lw=.65, color="#dce4ec")
        axis.axhline(len(patients)-.35, lw=.9, color="#acbbc9")
    left.set(yticks=[*range(len(patients)), len(patients)+.4], yticklabels=[*patients, "Mean"],
             ylabel="Patient", xlabel="Panel counts per 10,000 transcripts")
    overall = summary["primary"]
    if overall["patients"]:
        x = [overall["mean_invasive"], overall["mean_connective"]]
        y = len(patients)+.4
        left.plot(x, [y, y], lw=1.5, color="#9bafbf")
        left.plot(x[0], y, marker="s", ms=6, color=warm)
        left.plot(x[1], y, marker="o", ms=7, color=blue)
    left.invert_yaxis()
    right.set_xlabel("Difference, connective minus invasive")
    def legend(axis, marks, colours, labels):
        handles = [Line2D([], [], lw=0, marker=m, ms=6, color=c,
                          mfc="white" if m == "D" else c) for m, c in zip(marks, colours)]
        axis.legend(handles, labels, frameon=False, loc="upper center", bbox_to_anchor=(.5, 1.15), ncol=2)
    legend(left, "os", (blue, warm), ("Connective tissue", "Invasive cancer"))
    legend(right, "oD", (blue, navy), ("All labelled spots", "Adjacent pairs"))
    n, m = summary["primary"]["patients"], summary["adjacent"]["patients"]
    fig.supxlabel(f"HER2ST · {n} patients in the primary comparison and {m} with adjacent pairs. "
                  "Bars show 95% patient bootstrap intervals.", fontsize=10, color=navy)
    fig.savefig(out / "compartment_control.png", dpi=210)


def run(root=ROOT):
    out = root / "results/revision/control"
    out.mkdir(parents=True, exist_ok=True)
    src = Sources(root, out)
    status = dict(protocol_status="outside_E6", seed=SEED, design_sha256=digest(root / PLAN))
    def progress(step):
        status["step"] = step
        write_json(out / "state.json", status)

    progress("audit")
    audit(src)
    progress("external_metadata")
    files = src.pairs()
    progress("measurement")
    profiles, comparisons = [], []
    for section, (labels, counts) in files.items():
        record, contrasts = measure(section, pd.read_csv(labels, sep="\t"), read_counts(counts))
        profiles.append(record)
        comparisons.extend(contrasts)
        table(out / "alignment.tsv", profiles)
        status["processed"] = [p["section"] for p in profiles]
        progress("measurement")
    progress("conditional_null_then_inference")
    results = analyse(comparisons, out)
    results.update(dataset="HER2ST", post_hoc=True, original_E6_evaluable=False,
                   design_sha256=status["design_sha256"], control_type="regional expression",
                   source=f"https://github.com/{REPO}/tree/{REVISION}", license="none stated on GitHub",
                   reference="https://doi.org/10.1038/s41467-021-26271-2",
                   bootstrap_draws=BOOTSTRAPS, seed=SEED, alpha=ALPHA, scale=SCALE, genes=GENES)
    write_json(out / "summary.json", results)
    progress("validation")
    write_json(out / "validation.json", validate(files, out, results))
    progress("plot")
    plot(out, results)
    progress("done")
    return results


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
