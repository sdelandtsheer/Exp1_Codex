"""Rebuild headline claims from frozen tables only. No raw inputs, no network."""
from __future__ import annotations

import json
import math
from pathlib import Path
import re
import subprocess
import sys

import numpy as np
import pandas as pd
import pyarrow as pa


HERE = Path(__file__).resolve().parent
I = HERE.parent
ROOT = I.parent
C = I / "archive/Exp1_Claude/spaceclones"
X = ROOT / "spaceclones"
CKEY = ["dataset", "section", "generator", "size"]
XKEY = ["platform", "dataset", "section_id", "size", "generator", "clone"]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def tab(path):
    return pd.read_csv(path, sep="\t", keep_default_na=False)


def save(rows, name):
    pd.DataFrame(rows).to_csv(HERE / f"{name}.tsv", index=False, sep="\t", lineterminator="\n")


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def rel(path):
    return path.relative_to(ROOT).as_posix()


def check_equal(actual, expected, what, tol=1e-12):
    require(math.isclose(float(actual), float(expected), rel_tol=0, abs_tol=tol), f"{what}: {actual} vs {expected}")


def integer(value, tolerance=1e-6):
    result = round(float(value))
    check_equal(result, value, "non-integral count", tolerance)
    return result


def archive_counts(frame):
    """Verify every archived finite test count before combining across rows."""
    numerators = []
    for r in frame.itertuples():
        hits = np.asarray(json.loads(r.rej_units))
        sizes = np.asarray(json.loads(r.tests_units))
        require(hits.ndim == 1 and hits.dtype.kind in "iu" and sizes.dtype.kind in "iu"
                and hits.shape == sizes.shape and np.all((0 <= hits) & (hits <= sizes)),
                "inconsistent unit count vectors")
        require(0 < sizes.sum() == r.n_tests, "unit test count mismatch")
        n = int(hits.sum())
        check_equal(n/r.n_tests, r.fpr05, "archived fpr05")
        numerators.append(n)
    return frame.assign(positives=numerators)


class Ledger:
    def __init__(self):
        self.headlines = tab(I / "headlines.tsv")
        self.rows = []

    def add(self, source, metric, stratum, path, *, test, endpoint, pooling, interval="none",
            numerator="", denominator="", estimate=None, detail=None, selector="", support="",
            low="", high="", check=True, tol=1e-12):
        if estimate is None:
            estimate = numerator / denominator
        line = ""
        if check:
            h = self.headlines
            match = h[(h.source == source) & (h.metric == metric) & (h.stratum == stratum)]
            if detail:
                match = match[match.detail.str.startswith(detail)]
            require(len(match) == 1, f"ambiguous claim {source} {metric} {stratum}")
            line = int(match.index[0])+2
            check_equal(estimate, match.iloc[0].value, f"headline line {line}", tol)
        self.rows.append(dict(study=source, metric=metric, stratum=stratum, test=test, endpoint=endpoint,
                              numerator=numerator, denominator=denominator, estimate=estimate,
                              interval_unit=interval, low=low, high=high, pooling=pooling, support=support,
                              source=rel(path), selector=selector, headline_line=line))

    def finish(self):
        seen = sorted(r["headline_line"] for r in self.rows if r["headline_line"])
        require(seen == list(range(2, len(self.headlines)+2)), "missing or repeated headline")
        save(self.rows, "reconciliation")


def claude_e3(book):
    path = C / "results/E3/tables/fpr.parquet"
    base = pd.read_parquet(path, filters=[("data_state", "==", "as_released"), ("test", "==", "T2")])
    raw = archive_counts(base)
    all_tests = raw[raw.gene_class == "all"]
    require(not all_tests.duplicated(CKEY).any(), "duplicate E3 condition")
    require(len(all_tests) == 245 and all_tests.n_clones.sum() == 48848, "Claude placement denominator")
    gates = load(C / "results/gates/G2.json")["h2_statistics"]
    scope = raw[(raw["size"] >= 100) & (raw.generator == "transplant_D6")]
    cuts = scope[scope.gene_class.isin(["foreign_score", "foreign"])].copy()
    save(cuts[CKEY+["platform", "test", "gene_class", "n_eligible", "n_clones", "n_genes",
                    "n_tests", "positives", "fpr05"]], "claude_primary")
    for g in gates:
        require(g["test"] == "T2" and g["gene_class"] == "foreign_score", "Claude G2 selection changed")
        for cls, metric in [("foreign_score", "score_rejection"), ("foreign", "foreign_rejection")]:
            sub = cuts[(cuts.platform == g["platform"]) & (cuts.gene_class == cls)]
            k, n = int(sub.positives.sum()), int(sub.n_tests.sum())
            expected = g["by_class"][cls]
            check_equal(k/n, expected["rate"], f"{cls} {g['platform']}")
            require(sub.section.nunique() == expected["n_sections"], "Claude section count")
            book.add("Claude", metric, g["platform"], path, numerator=k, denominator=n,
                     check=cls=="foreign_score", test="T2, abs dev, 1000, p<.05", endpoint=cls,
                     pooling="released mask-feature tests", interval=g["interval"],
                     selector="as_released, transplant_D6, size class >=100, T2, "+cls,
                     support=f"{sub.section.nunique()} sections, {sub.n_clones.sum()} masks",
                     low=expected["lo"], high=expected["hi"])
    templates = pd.read_parquet(C / "results/E1/tables/shape_templates.parquet")
    lens = templates.groupby(["dataset", "size_class", "template_id"]).size().rename("points").reset_index()
    save(lens, "claude_templates")
    return all_tests


def codex_e3(book):
    path = X / "results/E3/tables/clone_metrics.parquet"
    g = load(X / "results/gates/G2.json")
    scope = pd.DataFrame([dict(platform=x["platform"], **s) for x in g["inputs"]["platforms"]
                          if x["state"] == "released" for s in x["exact_strata"]])
    keys = ["platform", "dataset", "section_id", "size", "test"]
    require(len(scope) == 14 and not scope.duplicated(keys[:-1]).any(), "G2 selection key")
    records = pd.read_parquet(path, filters=[
        ("state", "==", "released"), ("generator", "==", g["generator"]), ("size", ">=", 100),
        ("test", "in", ["T1","T2"]), ("gene_class", "in", ["foreign","score"])])
    records = records.merge(scope[keys], on=keys, validate="many_to_one")
    require(not records.duplicated(XKEY+["gene_class"]).any(), "repeated Codex E3 selection")
    strat = records.groupby(keys+["gene_class"]).agg(
        rejections=("reject", "sum"), tests=("genes", "sum"), masks=("clone", "size")).reset_index()
    save(strat, "codex_primary")
    bank = pd.read_parquet(X/"results/E1/tables/shape_templates.parquet",
                           columns=["dataset","sample_id","section_id","label","clone_id","n_cells"])
    sizes = tab(X / "results/E3/tables/placement_coverage.tsv")
    candidates = []
    for size in sorted(sizes.loc[sizes.generator=="transplant","size"].unique()):
        best = bank.loc[bank.n_cells>=size, "n_cells"].min()
        candidates.append(bank[bank.n_cells==best].assign(requested=size))
    save(pd.concat(candidates), "codex_templates")
    endpoints = tab(X / "results/E3/tables/primary_endpoints.tsv")
    for r in endpoints.itertuples():
        sub = strat[(strat.platform==r.platform) & (strat.gene_class==r.endpoint)]
        k, n = int(sub.rejections.sum()), int(sub.tests.sum())
        require((k,n,sub.section_id.nunique()) == (r.rejections,r.tests,r.sections), "Codex G2 counts")
        check_equal(k/n, r.rate, "Codex endpoint")
        book.add("Codex", r.endpoint+"_rejection", r.platform, path, numerator=k, denominator=n,
                 test="/".join(sorted(sub.test.unique()))+", p<=.05", endpoint=r.endpoint, interval=r.unit,
                 low=r.lo, high=r.hi, pooling="released mask-feature tests",
                 selector="G2 exact_strata including test, released, transplant, "+r.endpoint,
                 support=f"{r.sections} sections, {sub.masks.sum()} masks")


def claude_e4(book):
    path = C / "results/E4/tables/calibration.parquet"
    data = archive_counts(pd.read_parquet(path, filters=[("gene_class", "==", "all")]))
    grouped = data.groupby(["null","platform","scenario","generator"]).agg(
        requested=("n_clones","sum"), evaluated=("n_clones_tested","sum"),
        numerator=("positives","sum"), denominator=("n_tests","sum")).reset_index()
    grouped["rate"] = grouped.numerator / grouped.denominator
    save(grouped, "claude_calibration")
    n3 = grouped[grouped.null=="N3"]
    extremes = load(C / "results/gates/G3.json")["range_by_null"]["N3"]
    for name, row, expected in zip(("min","max"), (n3.rate.idxmin(),n3.rate.idxmax()), extremes):
        r = n3.loc[row]
        check_equal(r.rate, expected, "N3 pooled bound")
        book.add("Claude", "N3_rejection_"+name, "pooled strata", path,
                 test="N3 p<=.05", endpoint="all selected features including sums",
                 numerator=int(r.numerator), denominator=int(r.denominator),
                 pooling="across sizes within platform x scenario x generator, available tests",
                 selector=f"{r.platform} {r.scenario} {r.generator}",
                 support=f"{n3.evaluated.sum()}/{n3.requested.sum()} overall N3 masks")
    path = C / "results/E4/tables/power.parquet"
    gen = pd.read_parquet(path, filters=[("size", "==", 100), ("effect","==",.20)])
    for method in ["N0","N3"]:
        g = gen[gen.null == method]
        k = sum(integer(n * rate) for n,rate in zip(g.n_tests,g.detected) if n)
        n = int(g.n_tests.sum())
        check_equal(k/n, load(C/"results/E4/tables/selection.json")["power20"][method], "E4 power")
        book.add("Claude", "detection_E4", method, path, numerator=k, denominator=n,
                 test=method+" p<=.05", endpoint="selected intrinsic genes", check=False,
                 pooling="all available tests, growth plus D6 class", selector="size=100, effect=.20")


def codex_e4(book):
    path = X / "results/E4/tables/clone_metrics.parquet"
    raw = pd.read_parquet(path, columns=[*XKEY, "null","origin","scenario","tests","hits","reason",
                                         "power_hits","spike_genes"])
    summary = pd.DataFrame(load(X / "results/E4/tables/selection.json")["rows"])
    for method in ("N3", "N0"):
        part = raw[raw.null == method]
        for row in summary[summary.null==method].itertuples():
            active = part[part.platform == row.platform]
            chosen = active[(active.scenario=="base") & (active.generator=="transplant")] if (
                row.scenario=="transplant") else active[active.scenario==row.scenario]
            k, n = int(chosen.hits.sum()), int(chosen.tests.sum())
            require((len(chosen), chosen.tests.count()) ==
                    (row.expected, row.evaluable), f"Codex coverage {row}")
            if n:
                require((k,n) == (row.positives,row.tests), "Codex calibration counts")
                check_equal(k/n, row.rate, "Codex E4 rate")
            else:
                require(pd.isna(row.rate) and row.evaluable == 0, "missing cell has an estimate")
    n3 = summary[summary.null=="N3"]
    complete = n3[n3.complete]
    require(len(complete) == len(summary[(summary.null=="N0") & summary.complete]), "support count changed")
    for name, count in (("scheduled", len(n3)), ("complete", len(complete)),
                        ("within_target", int(complete.rate.between(.03,.07).sum())),
                        ("below_broad", int((complete.rate<.02).sum()))):
        book.add("Codex", "N3_"+name, "platform x scenario", path, estimate=count, numerator=count,
                 denominator=len(n3) if name in ["scheduled","complete"] else len(complete),
                 test="N3 p<=.05", endpoint="filtered genes", pooling="count of settings",
                 selector="E4 N3 incl transplant subset of base, "+name)
    base = raw[(raw.scenario=="base") & (raw.origin=="E3") & (raw["size"]==100)].copy()
    valid = base[base.tests.notna() & base.spike_genes.gt(0)].copy()
    valid["power"] = valid.power_hits.map(lambda a: a[2])
    require(not valid.duplicated(XKEY+["null"]).any(), "repeated method/mask in Codex")
    prior = tab(X / "results/revision/remedy/original_power.tsv")
    for support, methods in [("pair", ["N0","N3"]), ("all_five", ["N0","N1","N2","N3","N4"])]:
        shared = valid[valid.null.isin(methods)].groupby(XKEY).size()
        shared = shared[shared==len(methods)].reset_index()[XKEY]
        archival = prior[(prior["scope"]=="size") & (prior.support==support) & (prior.null=="N3")
                         & (pd.to_numeric(prior["size"],errors="coerce")==100)].iloc[0]
        for method, prefix in [("N0","n0_"), ("N3","")]:
            m = shared.merge(valid[valid.null==method], on=XKEY, validate="one_to_one")
            require(len(m) == archival.matched and m.tests.sum() == archival.tests and
                    m.spike_genes.sum() == archival.spike_tests, "Codex power denominator")
            for name, hit, count in [("fpr","hits","tests"), ("detection","power","spike_genes")]:
                k, n = int(m[hit].sum()), int(m[count].sum())
                check_equal(k/n, archival[prefix+name], "Codex power archive")
                book.add("Codex", prefix+name, support, path, test=method+" p<=.05",
                         endpoint="all filtered genes" if name=="fpr" else "50 sampled intrinsic genes +20%",
                         numerator=k, denominator=n, pooling="mask-gene tests",
                         selector="E3 base size=100 intersection "+",".join(methods),
                         support=f"{len(m)} masks")


def finite_denominator(rates, planned):
    """Identify possible finite denominators from the entire published ROC grid."""
    rates = np.asarray(rates, float)
    options = np.arange(50, planned+1, 50)
    counts = rates[:, None]*options
    return options[np.max(abs(counts - np.round(counts)), axis=0)<1e-6]


def revision(book):
    path = C/"results/R2/tables/matched_power.tsv"
    raw = tab(path)
    roc = tab(path.with_name("roc.tsv"))
    for row in raw[(raw.platform=="all") & raw.null.isin(["N0z","N3"]) & (raw.effect==.2)].itertuples():
        group = roc[(roc.platform=="all") & (roc.null==row.null) & (roc.gen==row.gen)]
        planned = row.n_clones*50
        options = finite_denominator(group[["fpr","tpr"]].to_numpy().ravel(), planned)
        require(len(options)==1 and row.n_clones==1200, "ambiguous Claude ROC denominator")
        finite = int(options[0])
        for metric in ("fpr_nominal", "power_nominal", "power_matched"):
            estimate = getattr(row, metric)
            matched = metric=="power_matched"
            book.add("Claude", metric, row.gen, path, detail=row.null+" +20%",
                     estimate=estimate, numerator="interpolated" if matched else integer(estimate*planned),
                     denominator=finite if matched else planned,
                     test=row.null+(" interpolated FPR=.05" if matched else " p<.05"),
                     endpoint="50 sampled intrinsic genes"+(" +20%" if metric!="fpr_nominal" else ""),
                     pooling="pooled empirical ROC" if matched else "nominal, NaN comparison counts as false",
                     interval="300 within-section mask resamples" if matched else "none",
                     low=row.power_matched_lo if matched else "", high=row.power_matched_hi if matched else "",
                     selector=f"all, {row.gen}, {row.null}, effect=.20",
                     support=f"{row.n_clones} scheduled masks, {finite//50} inferred finite from ROC")
    path = C/"results/R1/tables/relabel_splits.tsv"
    summary = load(path.with_name("relabel_summary.json"))
    splits = tab(path)
    require(len(splits) == summary["n_splits"] == math.comb(summary["n_control_lesions"],4),
            "R1 split count changed")
    for name in ("disc_spot_median","disc_lesion_median","fpr_spot","fpr_lesion","shuffled_fpr_spot"):
        source = path if not name.startswith("shuffled") else path.with_name("relabel_negative_control.tsv")
        if name.startswith("disc"):
            estimate = splits[name.removesuffix("_median")].median()
            k, n = "median", len(splits)
        else:
            rates = tab(source)[name.removeprefix("shuffled_")]
            n = len(splits)*summary["n_genes"]*(len(rates) if source!=path else 1)
            k = integer(rates.mean()*n, 1e-4)
            estimate = k/n
        check_equal(estimate, summary[name], "R1 aggregate", 6e-11)
        book.add("Claude", name, "KP phenotype groups", source, test="R1 within-section contrasts",
                 estimate=estimate, numerator=k, denominator=n, tol=6e-11,
                 endpoint="10310 tested genes", pooling="median split discoveries" if name.startswith("disc")
                 else "pooled split-gene tests", selector=name, support="13 annotated KP groups, 715 splits")
    path = X/"results/revision/fidelity/agreements.tsv"
    for row in tab(path).itertuples():
        if row.reference_genes != 175:
            continue
        book.add("Codex", "coefficient_agreement", row.observed, path, test=row.reference,
                 endpoint="Moran I", pooling=row.precision, numerator=row.concordant,
                 denominator=row.reference_genes, selector=row.reference+" vs "+row.observed, check=False)


def run():
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)
    subprocess.run([sys.executable, "-B", str(I/"verify.py")], check=True)
    actual = subprocess.check_output([sys.executable, "-B", str(I/"extract.py")], text=True)
    require(actual.splitlines()==(I/"headlines.tsv").read_text(encoding="utf-8").splitlines(),
            "headline extractor differs")
    book = Ledger()
    claude_e3(book)
    codex_e3(book)
    claude_e4(book)
    codex_e4(book)
    revision(book)
    book.finish()
    print("Verified", len(book.headlines), "headline rows and", len(book.rows), "comparisons")


if __name__ == "__main__":
    run()
