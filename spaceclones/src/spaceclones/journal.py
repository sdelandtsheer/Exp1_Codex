"""Compose the journal version from locked results and the revision analyses."""
import argparse
import json
from pathlib import Path
import re

import pandas as pd

from .journal_layout import Block, render_docx, render_pdf


def one(rows, **filters):
    for k, v in filters.items():
        rows = rows[rows[k] == v]
    if len(rows) != 1:
        raise ValueError(f"{len(rows)} matches for {filters}")
    return rows.iloc[0]


def pc(x, digits=1):
    return f"{100*x:.{digits}f}%"


def ci(x, digits=1):
    return f"{pc(x.rate, digits)} ({pc(x.lo, digits)}–{pc(x.hi, digits)})"


def pp(x):
    return f"{100*x:+.2f}".replace("-", "−")


def signed(x):
    return f"{x:+.2f}".replace("-", "−")


class Paper:
    def __init__(self, root):
        self.root = root
        self.results = root / "results"
        self.reports = root / "reports"
        self.design = self.json("design.json")
        self.rule = self.design["rules"]
        self.gates = [self.json(f"gates/G{i}.json") for i in range(5)]
        self.g2 = [e for e in self.gates[2]["inputs"]["platforms"] if e["state"] == "released"]
        self.base = pd.read_csv(self.reports/"claims.tsv", sep="\t", keep_default_na=False)
        self.refs = {}
        for filename in ["articles", "datasets"]:
            path = f"revision/references/{filename}.tsv"
            for row in self.tsv(path).itertuples():
                if row.key in self.refs:
                    raise ValueError(f"Duplicate citation key {row.key}")
                self.refs[row.key] = (row.reference, path)
        self.cited = []
        self.blocks = []
        self.claims = []
        self.images = self.tables = 0

    def json(self, name):
        return json.loads((self.results/name).read_text(encoding="utf-8"))

    def tsv(self, name):
        return pd.read_csv(self.results/name, sep="\t")

    def cite(self, *keys):
        numbers = []
        for key in keys:
            if key not in self.refs:
                raise KeyError(key)
            if key not in self.cited:
                self.cited.append(key)
            numbers.append(self.cited.index(key) + 1)
        return "[" + ", ".join(map(str, sorted(numbers))) + "]"

    def add(self, text, source, selector, kind="body", rows=(), image=None):
        for path in source.split("|"):
            if not (self.results/path).is_file():
                raise FileNotFoundError(path)
        if not selector or not source:
            raise ValueError("Missing evidence")
        block = Block(kind, text, rows, image)
        self.blocks.append(block)
        self.claims.append(dict(block=len(self.blocks), kind=kind, claim=text,
                                source=source, row=selector,
                                figure=self.images if image else "",
                                table=self.tables if rows else "",
                                cells=json.dumps(rows, ensure_ascii=False) if rows else ""))

    def reuse(self, prefix, changes=(), extra="", more=""):
        """Reuse only a uniquely identified generated claim and its source keys."""
        found = self.base[self.base.claim.str.startswith(prefix)]
        if len(found) != 1:
            raise KeyError(prefix)
        item = found.iloc[0]
        text = item.claim
        for before, after in changes:
            if before not in text:
                raise ValueError(before)
            text = text.replace(before, after)
        self.add(text + extra, item.source + more, item.row)

    def heading(self, text, k="h3"):
        self.blocks.append(Block(k, text))

    def table(self, title, rows, source, selector):
        self.tables += 1
        self.add(f"Table {self.tables}. {title}", source, selector, "table",
                 tuple(tuple(map(str, row)) for row in rows))

    def figure(self, path, legend, source, selector):
        self.images += 1
        self.add(f"Figure {self.images}. {legend}", source, selector, "figure",
                 image=self.results/path)

    def references(self):
        self.heading("References", "h2")
        for i, key in enumerate(self.cited, 1):
            ref, source = self.refs[key]
            self.add(f"[{i}] {ref}", source, key, "ref")

    def export(self, proofs=False):
        target = self.reports / "FINAL_MANUSCRIPT"
        revision = self.reports / "revision"
        revision.mkdir(exist_ok=True)
        s = "\n\n".join(b.markdown(self.reports) for b in self.blocks) + "\n"
        if re.search(r"(?i)codex|chatgpt|openai|[a-z]:\\users\\", s):
            raise ValueError("Identifying text in manuscript")
        target.with_suffix(".md").write_text(s, encoding="utf-8")
        # End records on the mandatory selector rather than empty table fields.
        columns = ["block", "kind", "claim", "figure", "table", "cells", "source", "row"]
        pd.DataFrame(self.claims, columns=columns).to_csv(revision/"claims.tsv", sep="\t", index=False)
        render_docx(self.blocks, target.with_suffix(".docx"))
        audit = render_pdf(self.blocks, target.with_suffix(".pdf"),
                           self.root/"data/journal-proofs" if proofs else None)
        print(f"{len(audit)} pages, {len(self.claims)} claims, {self.images} figures, "
              f"{self.tables} tables, {len(self.cited)} references")
        print("Page, final line, used height (pt)", audit)


def opening(p):
    p.heading("Spatial sampling can mimic a clonal expression signal in spatial transcriptomics", "title")
    p.heading("Abstract", "h2")
    first = len(p.blocks)
    p.heading("Background")
    p.add("Cells from a common ancestor can share a neighbourhood. We asked how often tests "
          "against other cells flag differences when a synthetic lineage label has no effect on expression.",
          "design.json", "benchmark and measurement")
    p.heading("Results")
    coverage = p.tsv("E3/tables/placement_coverage.tsv")
    cohort = one(p.tsv("revision/remedy/cohorts.tsv"), study="original")
    m = p.tsv("E3/tables/matched_geometries.tsv").query("alternative == 'scattered'")
    alpha = pc(p.design["alpha"], 0)
    intervals = ", ".join(f"{e['platform']} {ci(pd.Series(e))}" for e in p.g2)
    individual = max(next(v["rate"] for v in x["candidates"] if v["gene_class"] == "foreign")
                     for x in p.g2)
    num = coverage[["dataset", "section_id"]].drop_duplicates().shape[0]
    control = p.tsv("revision/known_law/platform.tsv").query("method=='known_law'")
    p.add(f"We placed {coverage.placed.sum():,} synthetic groups on {num} sections across "
          f"{coverage.platform.nunique()} platforms. The primary analysis used "
          f"{cohort.targets:,} placements of observed shapes on {cohort.sections} sections. "
          f"At nominal {alpha}, rejection rates for summed markers of neighbouring cell types "
          f"were {intervals}. The {pc(p.design['config']['analysis']['confidence'], 0)} intervals "
          "resampled sections or, for Slide-tags, placements alone. "
          f"With equal section weights, transferred groups yielded {pc(m.primary.min())}–{pc(m.primary.max())} "
          f"versus {pc(m.other.min())}–{pc(m.other.max())} for scattered groups. "
          f"Pooled individual-marker rejection reached at most {pc(individual)}. "
          "Slide-tags showed a shifted score distribution, MERFISH greater dispersion and Xenium "
          "both patterns. Evidence for misassignment was inconclusive. No correction met the joint "
          "coverage and calibration rule. Replaying the known placement law yielded "
          f"{pc(control.before_rate.min())}–{pc(control.before_rate.max())} rejection, rising to "
          f"{pc(control.after_rate.min())}–{pc(control.after_rate.max())} after a "
          f"{pc(p.rule['power_effect'],0)} spike.",
          "design.json|E3/tables/placement_coverage.tsv|revision/remedy/cohorts.tsv|gates/G2.json|"
          "E3/tables/matched_geometries.tsv|gates/G3.json|revision/grid/summary.tsv|"
          "revision/selection/platform.tsv|revision/known_law/platform.tsv",
          "all placements, original cohort, released endpoints, scattered and known-law comparisons")
    p.heading("Conclusions")
    p.add("Summed markers can distinguish regions even when ancestry contributes nothing by design. "
          "Test spatially plausible null groups, report failed placements and seek regions where "
          "ancestry and location separate.",
          "gates/G2.json|gates/G3.json", "interpretation of H2 and H4")
    words = sum(len(b.text.split()) for b in p.blocks[first:])
    if words > 200:
        raise ValueError(f"{words} abstract words")
    p.add("Keywords   Spatial transcriptomics, lineage tracing, spatial autocorrelation, "
          "randomization tests, differential expression", "design.json", "analysis scope", "note")

    p.heading("Background", "h2")
    p.add("Consider a clone near a tumour boundary. Stromal markers could be higher there because "
          "of local signalling, neighbouring transcripts assigned across a cell boundary, or "
          "an inherited programme. Comparing the clone with cells from the tumour interior "
          "answers a useful question about measured differences. The same comparison cannot "
          "determine which explanation produced them.",
          "EL/bibliography.tsv|design.json", "motivating example, Mitchel and design")
    p.add(f"SpaceBar contrasts expression across imaged barcode groups {p.cite('Kinsler')}. "
          f"PEtracer reconstructs ancestry and compares lineage and spatial autocorrelation {p.cite('Koblan')}. "
          f"Segmentation errors can alter differential expression and interaction calls {p.cite('Mitchel')}, "
          f"while spatial differential expression models such as smiDE address dependence between "
          f"locations {p.cite('Vasconcelos')}. The general risk of treating correlated cells as "
          f"independent replicates is familiar in single-cell analysis {p.cite('Zimmerman')}.",
          "EL/bibliography.tsv", "Kinsler, Koblan, Mitchel, Vasconcelos, Zimmerman")
    p.add(f"The SOUR preprint describes joint estimation of spatial and heritable contributions "
          f"to tumour heterogeneity {p.cite('Weine')}. Here the aim is diagnostic. We keep measured "
          "counts fixed and move synthetic labels across a section. Any association then arises "
          "without an assigned lineage effect. We measure how often a conventional test detects "
          "one, whether the result depends on aggregation or depth, and how much of the benchmark "
          "remains accessible to spatially restricted comparisons. We do not compare fitted models "
          "or estimate the error rate of published discoveries.",
          "EL/bibliography.tsv|design.json", "Weine abstract and scope of benchmark")


def methods(p):
    d = p.design
    p.heading("Methods", "h2")
    p.heading("Estimand and analysis sequence")
    p.add("For a fixed section, marker panel and group size, the estimand is the fraction of "
          "successful placements and features yielding a nominal rejection. The synthetic label "
          "changes membership alone. Under this lineage null the measured expression field can "
          "still vary in space. A rejection counts as an error only if interpreted as evidence "
          "that ancestry caused the difference. It may be a valid detection of marginal association.",
          "design.json|gates/G2.json", "screen, rules and pooled denominator")
    p.reuse("An autonomous AI agent", extra=" AI also developed the follow-up analyses and drafted "
            "the manuscript. The protocol was not externally registered. The tests of score definition, "
            "alternative templates and depth, the paired power audit, the external regional comparison "
            "and the numerical supplement audit followed the primary results.")
    p.heading("Tissue and annotation")
    p.reuse("We required open processed", [
        ("We chose malignant cells, epithelial cells or the most frequent type in that order.",
         "The preferred populations were malignant cells, epithelium and the most frequent type, in that order.")])
    p.add(f"Lineage and spatial resources included PEtracer mouse tumours {p.cite('Koblan','D2','D2GEO')}, "
          f"KP-Tracer {p.cite('Jones','D4')}, including Slide-tags nuclei {p.cite('Russell')}, "
          f"SUMMIT {p.cite('Bracht','D5')} and Spatio-DARLIN {p.cite('Gao','D7')}. Additional sections "
          f"came from Xenium lung {p.cite('Bilous','S1','Dong')} and breast {p.cite('Janesick','S2','S2Ref')} "
          f"collections, tissue arrays {p.cite('Wang','S3','S3GEO')} and Spatial Touchstone {p.cite('Plummer','S4')}. "
          "A dataset can contribute to instrument testing without supplying a usable marker panel or clone label.",
          "admission.tsv|revision/references/datasets.tsv", "admitted resources")
    p.reuse("We discarded Delaunay")
    p.reuse("The sensitivity graph")
    p.reuse("For PEtracer we considered")
    p.heading("Markers of neighbouring cell types")
    p.reuse("PEtracer required")
    p.reuse("A gene was foreign")
    p.reuse("For the Xenium nuclear")
    p.heading("Calibration with a known growth process")
    p.reuse("We simulated")
    p.reuse("We retained tissues")
    p.heading("Synthetic groups on measured tissue")
    p.reuse("Timing the first", [
         ("Timing the first usable section selected", "A timing pilot selected"),
         ("Where scheduled, we attempted", "For the robustness analysis we attempted"),
         ("25% or 50%", "25%")],
        extra=" The larger dispersal setting was outside the selected schedule.")
    p.reuse("For each transplant")
    p.heading("Statistical tests")
    p.reuse("We screened each method", [("each method", "the individual-gene tests")],
            extra=" The screen assessed pooled genes. It did not establish calibration for sums.")
    p.reuse("Non-foreign genes", [("LIANA’s CellPhoneDB implementation",
            f"the CellPhoneDB implementation in LIANA {p.cite('Dimitrov')}")],
            more="|EL/protocol_references.tsv")
    p.reuse("Two-sided mean tests", [("the winning class", "the selected feature class")])
    p.heading("Alternative reference distributions")
    p.reuse("We considered unrestricted")
    p.reuse("The full design assessed",
            extra=" Boundary swaps and altered eligibility applied to ordinary growth. "
            "The transplantation scenario reused a subset of the base grid. These settings "
            "overlap and cannot be counted as independent replications.")
    p.reuse("For power we sampled", extra=" Calibration used the full filtered gene panel. "
            "Only the sampled intrinsic genes entered the main injection experiment. A detection "
            "is any rejection after injection, including a rejection already present at baseline.")
    p.reuse("The supplemental resolution")
    p.reuse("We reused those draw")
    p.heading("Reconstruction of a lineage analysis")
    p.reuse("In the expanded tumour", [("In the expanded tumour", "In the expanded tumour (M3, tumour 1)")],
            extra=f" We compared the reconstructed values against the "
            f"source supplement, scripts and deposited statistics {p.cite('D2S26','D2Code','D2CSV')}.",
            more="|revision/references/datasets.tsv|E5/tables/source_audit.tsv")
    p.reuse("The study-specific")
    p.heading("Decision rules fixed before analysing tissue")
    p.reuse("Compactness required")
    p.reuse("Mechanistic support")
    p.reuse("Calibration required")

    p.heading("Follow-up analyses")
    data = p.json("revision/control/summary.json")
    depth = one(p.tsv("revision/scores/depth.tsv"), scope="platform", policy="primary",
                generator="transplant")
    p.add("We reconstructed each section’s chosen test and reference draws and verified rejection "
          "counts against the stored placements. Within a section and size we contrasted the two "
          "placement distributions. We averaged rates over sizes within each section, then over "
          "sections within platform. We also omitted each section in turn. No arbitrary pairing "
          "of scattered and transferred groups was assumed.",
          "revision/scores/verification.tsv|revision/scores/omissions.tsv", "primary policy, released panel")
    p.add("We repeated the comparison for total counts per cell, marker sums divided by cell "
          "totals, and sums restricted to individually testable markers. For matched comparisons "
          "we removed sources with no surviving marker from both panels, averaged single-gene "
          "rejection within source, then weighted sources equally. After verifying that nuclear "
          "counts were a subset of released counts, we drew "
          f"{int(depth.replicates)} replicate datasets by multivariate hypergeometric sampling "
          "of molecules within each cell to its observed nuclear depth. This preserves released "
          "composition in expectation. We retained cells with zero nuclear counts.",
          "revision/scores/libraries.tsv|revision/scores/depth.tsv|revision/scores/sources.tsv",
          "all eligible cells and marker sources, primary Xenium depth replicates")
    alt = p.tsv("revision/shapes/templates.tsv").query("role == 'alternate'")
    per = alt.groupby(["size", "sample_id"]).size()
    if per.min() != per.max():
        raise ValueError("Unequal template counts")
    p.add(f"To vary geometry we chose the {per.min()} smallest additional eligible tree clades "
          f"per size from each of {alt.sample_id.nunique()} mice, excluding the original template. "
          f"We attempted {d['m']} placements per template, size and section with the original "
          "algorithm. Within each size, we averaged over successful templates within section "
          "and then over sections. We repeated this calculation omitting each template. "
          "Unplaceable groups contributed to coverage alone.",
          "revision/shapes/templates.tsv|design.json", "alternate records, masks per condition")
    p.add("A directional pattern prompted a further diagnostic. For each nonconstant score we "
          "centred the group sum of midranks (rank test) or measurements (mean test) and divided "
          "by its standard deviation under uniform sampling without replacement. Let M be the mean "
          "squared standardized sum and V its sample variance over placements. Their difference "
          "B equals the mean product over distinct placement pairs. For independent placements "
          "conditional on tissue and success, B estimates the squared shift in the centre and V "
          "estimates variation around it. Small negative estimates of B were retained. We averaged "
          "components over scores, sizes and sections in that order.",
          "revision/selection/platform.tsv", "moment definitions for primary score comparisons")
    p.add("For each spatial reference method we counted missing settings relative to unrestricted "
          "testing. We compared pre- and post-injection calls on the same features and placements "
          "for each method and its unrestricted comparator. We repeated comparisons on the "
          "intersection of all methods. Fresh growth labels on additional PEtracer sections tested "
          "transfer under ordinary and dispersed growth. We checked two descriptive criteria, "
          f"{pc(p.rule['calibration'][0],0)}–{pc(p.rule['calibration'][1],0)} baseline rejection "
          f"and detection at least {pc(p.rule['retention'],0)} of matched N0. Matching covariates "
          "remained fixed during injection. We resampled original sections or, for additional sections, mice.",
          "revision/grid/summary.tsv|revision/remedy/paired_rates.tsv|design.json",
          "pair and all_five, original and transfer")
    law = p.json("revision/known_law/manifest.json")
    p.add("As a final exploratory control, we compared group totals against independent "
          f"transfers from the same template and placement rule. We retained the first "
          f"{law['bank']} successes from batches of {law['batch_requests']} requests, allowing "
          f"{law['batches_max']} batches per section and size. Targets and references are "
          "exchangeable under this synthetic null conditional on successful placement. Inclusive "
          "tails therefore control marginal rejection over repeated targets and banks, with possible "
          "conservatism from ties. We repeated the paired injection for marker sums, adding Poisson "
          "increments based on each cell and its eligible neighbours and updating overlapping "
          "references. This control followed the analysis of directional shifts.",
          "revision/known_law/manifest.json|revision/known_law/coverage.tsv", "sampler, shared banks and effect")
    p.add(f"Neither planned positive control was eligible. Separately, we used HER2ST pathology "
          f"annotations {p.cite('HER2ST')} to contrast connective tissue with invasive cancer. For "
          f"each region we divided pooled counts of {', '.join(data['genes'])} by all pooled counts "
          f"and scaled by {data['scale']:,}. We averaged within-patient differences with equal "
          "patient weights. We enumerated every sign assignment to test the absolute mean, counting "
          "ties, and bootstrapped patients. A local comparison maximized disjoint adjacent pairs "
          "including diagonals, then minimized total distance.",
          "revision/control/summary.json|revision/references/datasets.tsv", "regional score, design and adjacent sensitivity")


def substrate(p):
    p.heading("Results", "h2")
    p.heading("Known growth can calibrate a simulated comparison")
    p.reuse("In the regional model", [("a false-positive rate", "a rejection rate")],
            extra=f" Figure {p.images+1} shows how rejection varied with panel size and transfer.")
    p.reuse("Using the first clone")
    d = p.design
    p.figure("E0/figures/Fig1.png",
        f"Simulated labels on the same expression field. A and B show a compact group and "
        "scattered cells, then epithelial counts after molecular transfer. Grey cells are stroma. "
        f"C summarizes {d['m']} placements per tissue in {d['n']} independent tissues per architecture. "
        "Rows vary marker number and epithelial expression. D compares naive and growth-matched tests "
        "with tissue bootstrap intervals. The matched test uses one target per tissue.",
        "design.json|E0/tables/summary.tsv|E0/tables/map.tsv", "simulation grid and first regional tissue")
    p.heading("Observed clades were usually dispersed")
    p.reuse("Of 12 candidate")
    p.reuse("PEtracer contributed 131", [("The compactness hypothesis was refuted.",
            "The fixed rule refuted compactness in this single evaluable imaging collection.")])
    p.reuse("Label definition mattered",
            extra=f" Figure {p.images+1} shows the association with group size.")
    g = one(p.tsv("E1/tables/geometry_strata.tsv"), graph="released", group="pooled")
    p.figure("E1/figures/geometry_by_size.png",
        f"Neighbour sharing among {g.observations} PEtracer labels from {g.sections} sections "
        f"in {g.samples} mice. Each point is a clade or a seeded tumour. Neighbours outside the "
        "eligible population remain in the denominator. Nested clades and repeated sections can "
        "share biological material.",
        "E1/tables/geometry_strata.tsv|E1/tables/geometry_by_size.tsv", "released graph, pooled group")
    p.heading("Where the primary comparison was possible")
    instruments = p.tsv("E3/tables/instrument_check.tsv")
    nsec = instruments[["dataset", "section_id"]].drop_duplicates().shape[0]
    screen = p.tsv("revision/scores/instrument.tsv").query("selected")
    p.add(f"The individual-gene screen retained {instruments.passed.sum()} of {len(instruments)} "
          f"test and section combinations across {nsec} sections. In the later check on the actual "
          f"summed scores, {screen.score_in_band.sum()} of {len(screen)} chosen tests fell in the "
          f"screening band on the instrument draws (range {pc(screen.rate.min())}–{pc(screen.rate.max())}). "
          "Other sets of scattered labels can give different estimates.",
          "E3/tables/instrument_check.tsv|revision/scores/instrument.tsv", "all gene screens and selected score checks")
    p.reuse("Across the primary size range")
    p.add(f"SpaceBar lacked the required tumour counts in the reviewed files {p.cite('D1')}. "
          f"We could not obtain matching spatial matrices for SPACE-seq {p.cite('Jia','D3')} "
          f"or access the planned cellAdmix reference {p.cite('S5')}. The planned Perturb-map "
          f"comparison {p.cite('Dhainaut','D6')} also failed the minimum size criterion.",
          "admission.tsv|revision/references/datasets.tsv", "rejected collections")
    p.reuse("Slide-tags contributed")
    p.reuse("The primary PEtracer")
    templates = p.tsv("revision/shapes/templates.tsv").query("role == 'original'").sort_values("size")
    a, b = list(templates.itertuples())
    p.add(f"The algorithm selected only one original shape at each primary size. The {a.size}-cell "
          f"clade came from section {a.section_id}. The {b.size}-cell group was subsampled from "
          f"a {b.n_cells}-cell tumour in {b.section_id}. Thus size, template identity and lineage "
          "definition changed together.",
          "revision/shapes/templates.tsv", "original records")


def primary(p):
    p.heading("Summed markers drove the cross-platform result")
    evidence = "gates/G2.json|revision/scores/gate_audit.tsv"
    audit = p.tsv("revision/scores/gate_audit.tsv")
    rows = [("Platform", "Labels", "Sums", "Rate (interval)", "Genes", "Rate (interval)")]
    for e in p.g2:
        unit = one(audit, state="released", platform=e["platform"], endpoint="score")
        row = [e["platform"].replace("/MERSCOPE", ""), f"{unit.masks:,}"]
        for endpoint in ("score", "foreign"):
            s = pd.Series(next(x for x in e["candidates"] if x["gene_class"] == endpoint))
            row += [f"{s.rejections:,}/{s.tests:,}", ci(s)]
        rows.append(row)
    p.add(f"The summed marker rate exceeded {pc(p.rule['inflation'], 0)} on every evaluable platform. "
          "The prespecified cross-platform hypothesis was supported, although MERFISH/MERSCOPE and "
          "Xenium were borderline because their intervals crossed the threshold. No individual-marker "
          f"rate reached the threshold. Each count in Table {p.tables+1} is a placement paired "
          "with a score or a gene. A placement may reuse cells from another.",
          evidence+"|design.json", "released candidate classes, threshold and H2")
    p.table(f"Rejections per comparison and rates with {pc(p.design['config']['analysis']['confidence'],0)} bootstrap intervals", rows,
            evidence+"|design.json", "released, preferred test, both endpoint classes")
    p.add("MERFISH denotes MERFISH/MERSCOPE. The intervals resample sections for MERFISH and Xenium "
          "and placements from the observed tissue for Slide-tags. They describe each endpoint "
          "separately, conditional on its reference bank. They exclude uncertainty from selecting "
          "the higher rate or sampling new donors.",
          "gates/G2.json|design.json", "unit and pooling rule", "note")
    o = p.tsv("revision/scores/overlap.tsv").query("generator=='transplant' and platform=='Slide-tags'")
    slide = one(audit, state="released", platform="Slide-tags", endpoint="score")
    pl = p.tsv("revision/scores/platform.tsv")
    raw = pl.query("policy=='primary' and generator=='transplant'")
    direction = one(raw, platform="Slide-tags", endpoint="raw")
    libr = one(raw, platform="Slide-tags", endpoint="library")
    p.add(f"The largest estimate, on Slide-tags, came from {slide.masks:,} placements. Within "
          f"the contributing sections, pairs of labels shared on average {pc(o.mean_fraction_shared.min())} "
          f"and {pc(o.mean_fraction_shared.max())} of their members. Of {slide.reject:,} score "
          f"rejections, {int(direction.lower):,} had lower mean expression inside the label. "
          f"All {int(libr.reject):,} rejections for total counts had the same direction. "
          "The prominent signal was depletion.",
          "revision/scores/overlap.tsv|revision/scores/platform.tsv|revision/scores/gate_audit.tsv",
          "Slide-tags primary, pooled raw and library counts, pairwise overlap")
    p.heading("Section choice and marker membership")
    sect = p.tsv("revision/scores/section.tsv").query(
        "policy=='primary' and generator=='transplant' and endpoint=='raw'")
    omit = p.tsv("revision/scores/omissions.tsv").query(
        "policy=='primary' and generator=='transplant' and endpoint=='raw'")
    mer = omit[omit.omitted_dataset == "D2"]
    x = sect[sect.platform == "Xenium"]
    p.add(f"With equal weight for sizes and sections, rejection on Xenium ranged from "
          f"{pc(x[x.dataset == 'S1'].rate.mean())} in lung to an average of "
          f"{pc(x[x.dataset == 'S2'].rate.mean())} in breast tissue. The MERFISH result "
          f"ranged from {pc(mer.rate.min())} to {pc(mer.rate.max())} when omitting one "
          "section at a time. Thus the platform label conceals substantial variation in the "
          f"tumours and regions that contributed (Figure {p.images+1}).",
          "revision/scores/section.tsv|revision/scores/omissions.tsv", "primary, transferred raw sums")
    f = p.tsv("revision/scores/strata.tsv").query("policy=='primary' and endpoint=='raw'")
    p.figure("revision/figures/sections.png",
          f"Raw and fractional marker sums in {len(sect)} sections. Each line connects "
          f"independent sets of scattered and transferred groups of the same size, with "
          f"{p.design['m']} placements requested per geometry. Numbers give successful "
          f"transfers. The dashed line marks nominal {pc(p.design['alpha'],0)}. "
          f"The comparison uses {f[f.generator == 'transplant'].masks.sum():,} transferred "
          f"and {f[f.generator == 'scattered'].masks.sum():,} scattered groups. "
          "Coincident points can overlap. Lung and breast sections used Xenium.",
          "revision/scores/strata.tsv|design.json", "primary, raw and fraction, both generators")
    labels = [("Platform", "Geometry", "Sum", "Fraction", "Depth", "Matched", "Filtered", "Individual")]
    for e in p.g2:
        for gen in ["transplant", "scattered"]:
            sub = pl[(pl.policy == "primary") & (pl.platform == e["platform"]) & (pl.generator == gen)]
            labels.append([e["platform"].replace("/MERSCOPE", ""),
                           "Transferred" if gen == "transplant" else "Scattered"] +
                          [pc(one(sub, endpoint=name).rate) for name in
                           ["raw", "fraction", "library", "full_matched", "screened", "individual_by_source"]])
    p.table("Rejection after balancing sizes within sections and sections within platforms",
            labels, "revision/scores/platform.tsv", "primary, each endpoint and geometry, balanced rates")
    src = p.tsv("revision/scores/libraries.tsv")
    p.add("Fraction divides each score by total cell counts. Depth tests the total itself. "
          "The last three columns use identical source types. Matched retains each full sum, "
          "filtered sums only individually eligible genes and individual averages their separate "
          f"rejections. Filtering removed {int(src.sources.sum() - src.retained_sources.sum())} "
          f"of {src.sources.sum()} section-specific sources. All {src.eligible.sum():,} released "
          "libraries had positive totals.",
          "revision/scores/libraries.tsv", "all sections, sources and empty released libraries", "note")
    t1 = pl.query("policy=='all_t1' and platform=='Xenium' and generator=='transplant'")
    p.add(f"Dividing by total counts reduced the difference only modestly (Table {p.tables}). "
          "Sums of individually "
          "eligible markers still rejected more often than the average of those genes tested "
          "separately. Results also depended on test choice. Using the rank test throughout moved "
          f"the pooled Xenium individual-marker rate to {pc(one(t1, endpoint='individual').pooled_rate,2)}. "
          "That crossed the platform threshold only on Xenium.",
          "revision/scores/platform.tsv|design.json", "primary versus all_t1, individual, pooled and source matched")


def selection(p):
    p.heading("A shift in the centre and greater variation can both raise rejection")
    a = p.tsv("revision/selection/platform.tsv")
    raw = a[a.endpoint == "raw"]
    slides = one(raw, platform="Slide-tags", generator="transplant")
    mer = one(raw, platform="MERFISH/MERSCOPE", generator="transplant")
    scattered = raw[raw.generator == "scattered"]
    p.add(f"With scattered groups, the mean squared standardized score ranged from "
          f"{scattered.M.min():.2f} to {scattered.M.max():.2f}, close to its expected value "
          f"of unity (Table {p.tables+1}). With transferred groups on Slide-tags, a shift away "
          "from the random-cell "
          f"centre contributed {slides.B:.2f} of {slides.M:.2f}. The cells selected by successful "
          f"placements had {pc(slides.library_ratio)} of the mean total count across eligible "
          f"cells. MERFISH showed a different pattern. Variance across placements contributed "
          f"{mer.V:.2f} of {mer.M:.2f}, with relatively little systematic shift.",
          "revision/selection/platform.tsv", "raw, moments and mean library ratio for both generators")
    rows = [("Platform", "Geometry", "M", "Shift B", "Variance V", "Depth ratio", "Effective fraction")]
    for r in raw.itertuples():
        rows.append((r.platform.replace("/MERSCOPE", ""), "Transferred" if r.generator == "transplant"
                     else "Scattered", f"{r.M:.2f}", f"{r.B:.3f}".replace("-", "−"),
                     f"{r.V:.2f}", f"{r.library_ratio:.3f}", pc(r.effective_fraction)))
    p.table("Components of the mean squared standardized statistic for raw scores", rows,
            "revision/selection/platform.tsv", "raw, platform means, both geometries")
    p.add("M equals B plus V before rounding. Depth ratio compares mean library size among "
          "sampled and eligible cells. For inclusion frequencies w scaled to sum to unity over "
          "N eligible cells, the effective fraction is the reciprocal of N times the sum of "
          "squared w. It measures concentration of sampling in the observed placements. It is "
          "sensitive to placement count and cannot be interpreted as biological replication.",
          "revision/selection/strata.tsv", "definitions and interpretation", "note")
    p.add("The Slide-tags result is consistent with systematic selection of particular neighbourhoods. "
          "The MERFISH result is consistent with sampling internally correlated groups in different "
          "locations. Xenium showed both patterns. These components describe the statistic before "
          "thresholding. They do not partition rejections or identify a molecular cause.",
          "revision/selection/platform.tsv|revision/selection/strata.tsv", "raw, conditional interpretation")


def shapes(p):
    p.heading("Other tree shapes changed both rejection and feasibility")
    folder = "revision/shapes/"
    results = p.tsv(folder+"by_size.tsv")
    alt = results[results.role == "alternate"]
    omit = p.tsv(folder+"omissions.tsv")
    plan = p.json(folder+"run.json")
    rows = [("Platform", "Cells", "Placed", "Pairs", "Original", "Other clades", "Scattered", "Omit one")]
    for r in alt.itertuples():
        original = one(results, platform=r.platform, size=r.size, role="original")
        o = omit[(omit.platform == r.platform) & (omit["size"] == r.size)]
        rows.append([r.platform.replace("/MERSCOPE", ""), r.size, f"{r.placed:,}/{r.requested:,}",
            f"{r.supported_pairs}/{r.planned_pairs}", pc(original.rate) if original.placed else "—",
            pc(r.rate), pc(r.scattered_rate), f"{pc(o.rate.min())}–{pc(o.rate.max())}"])
    p.add(f"Of {plan['alternate_requested']:,} requests using {plan['alternate_templates']} additional "
          f"tree shapes, {plan['alternate_placed']:,} succeeded. At {alt['size'].min()} cells every "
          "alternate shape could be placed in every target section. Relative to scattered groups, "
          "rejection remained elevated on all platforms. Only Slide-tags and Xenium exceeded "
          f"{pc(p.rule['inflation'],0)} at that size, with the original and with every alternate "
          f"shape (Table {p.tables+1}).",
          folder+"run.json|"+folder+"by_size.tsv|"+folder+"by_template.tsv|design.json",
          "alternate totals and smaller size")
    p.table("Raw summed scores by size on the sections contributing to the primary comparison",
            rows, folder+"by_size.tsv|"+folder+"omissions.tsv", "both roles, alternate omissions")
    p.add("Placed gives successes per request for additional clades. Pairs gives combinations of "
          "clade and target section with any placement. Rates weight templates and sections equally "
          "where available. Omit one gives the range after dropping each alternate template. A dash "
          "indicates no feasible transfer. Only the contributing Slide-tags sections enter this check.",
          folder+"by_size.tsv|"+folder+"omissions.tsv", "weighting and denominator definitions", "note")
    large = one(alt, platform="Slide-tags", size=alt["size"].max())
    p.add(f"At {large['size']} cells, only {large.templates_used} of {large.templates_planned} "
          f"additional clades fit either Slide-tags section. The estimate of {pc(large.rate)} rests "
          f"on {large.placed} of {large.requested:,} requested placements. One section contributed "
          "half of that estimate from a single successful placement. Omitting its template removed "
          "the section. This estimate illustrates selection by feasibility and cannot be "
          "extrapolated to all shapes.",
          folder+"by_size.tsv|"+folder+"by_section.tsv|"+folder+"omissions.tsv",
          "Slide-tags larger size, alternate")


def mechanisms(p):
    p.heading("A nuclear restriction and a gene-class contrast point in different directions")
    p.reuse("Median fractions of counts")
    p.reuse("Restricting lung")
    classes, measurement = list(p.tsv("E3/tables/h3_contrasts.tsv").itertuples())
    p.add(f"Rejection was lower for individual foreign than intrinsic genes by "
          f"{abs(classes.difference)*100:.2f} percentage points (foreign minus intrinsic "
          f"{pp(classes.lo)} to {pp(classes.hi)}, {classes.n_sections} sections). Released counts "
          f"gave more rejections than nuclear counts by {measurement.difference*100:.2f} points "
          f"({pp(measurement.lo)} to {pp(measurement.hi)}, {measurement.n_sections} sections). "
          "The latter contrast included all genes and scores. One breast section contributed "
          "intrinsic genes alone and was ineligible for the score comparison below. Evidence "
          "for a contribution from transcript misassignment was inconclusive.",
          "E3/tables/h3_contrasts.tsv|gates/G2.json|E3/tables/clone_metrics.parquet",
          "both contrasts and H3, nuclear breast section GSM7780155")
    p.reuse("The intended comparison")
    z = p.tsv("revision/scores/depth.tsv").query("policy=='primary' and generator=='transplant'")
    full = one(z, scope="platform")
    lung = one(z, dataset="S1")
    p.add(f"Restricting the comparison to Xenium sums with equal section weights gave "
          f"{pc(full.released)} rejection for released counts, {pc(full.thinned)} for random "
          f"thinning to nuclear depth and {pc(full.nuclear)} for observed nuclear counts. "
          f"The standard deviation across thinning replicates was {full.thinning_sd*100:.2f} points "
          "and reflects random sampling of molecules alone. "
          f"In lung, thinning instead gave a lower rate than nuclear counts "
          f"({pc(lung.thinned)} versus {pc(lung.nuclear)}). Reduced detection alone can produce "
          "part of the aggregate decline. The residual also reflects which molecules are nuclear.",
          "revision/scores/depth.tsv", "primary, transferred scores, platform and lung rows")
    p.heading("Other readouts of group differences")
    p.reuse("With Benjamini")
    p.reuse("Of 11,358 nominally")
    p.reuse("Interaction testing was possible")


def remedies(p):
    p.heading("Feasibility constrained every calibration decision")
    g = p.tsv("revision/grid/summary.tsv")
    base = one(g, method="N0")
    reasons = p.tsv("revision/grid/failures.tsv").groupby("scenario").size()
    p.add(f"Even unrestricted scrambling had all targets in only {base.complete} of "
          f"{base.scheduled} platform and scenario combinations. Incomplete tests of boundary "
          f"swaps affected {reasons['corrupt']} platforms, unavailable changes in cell type "
          f"affected {reasons['eligibility']} and disconnected tissue limited dispersed growth "
          f"on {reasons['fpp25']}. The full-coverage criterion was therefore unattainable on "
          "these inputs. No candidate qualified. The joint remedy hypothesis was refuted under "
          f"the fixed rule (Table {p.tables+1}), and there was no selected method for a formal "
          "retention decision.",
          "revision/grid/summary.tsv|revision/grid/failures.tsv|gates/G3.json",
          "N0 availability, unique platform counts, H4 and selected null")
    matched = p.tsv("revision/remedy/original_power.tsv")
    size, effect = p.rule["power_size"], p.rule["power_effect"]
    rows = [("Reference", "Base labels", "Complete", "In band", "Matched", "Detected", "N0")]
    for r, label in zip(g.itertuples(), ["N0  Random", "N1  Regrow", "N2  Rigid", "N3  Shift", "N4  Pairs"],
                        strict=True):
        tail = ["—"]*3
        if r.method != "N0":
            hit = one(matched, scope="size", support="pair", size=size, null=r.method)
            tail = [f"{hit.matched:,}", pc(hit.detection), pc(hit.n0_detection)]
        rows.append([label, f"{r.base_evaluable:,}", f"{r.complete}/{base.complete}",
                     f"{r.within_target}/{r.complete}" if r.complete else "—", *tail])
    p.table("Applicability, calibration and detection on matched placements", rows,
            "revision/grid/summary.tsv|revision/remedy/original_power.tsv",
            "each method, complete conditional on N0, original size-specific paired detection")
    low, high = p.rule["calibration"]
    p.add(f"Base labels count tests possible among {base.base_available:,} original groups. "
          f"Complete uses the {base.complete} settings fully available to N0. In band counts "
          f"complete settings with {pc(low,0)}–{pc(high,0)} rejection across filtered genes. "
          f"The final columns compare detection after a {pc(effect,0)} spike on the same "
          f"{size}-cell groups and sampled intrinsic genes. A dash means no applicable comparison.",
          "revision/grid/summary.tsv|design.json", "N0 and calibration, size and effect rules", "note")
    shift = one(g, method="N3")
    p.add(f"Reflected shifts evaluated every available target, yet {shift.below_broad} complete "
          f"settings fell below even the broader {pc(p.rule['approximate'][0],0)} lower bound. "
          "All spatial methods detected the injected signal less than half as often as their "
          "unrestricted comparator on matched groups at the designated size. High unrestricted "
          "detection can include many baseline rejections.",
          "revision/grid/summary.tsv|revision/remedy/original_power.tsv|design.json",
          "N3 and paired power at the primary size")
    p.reuse("The individual-gene calibration grid")
    comparison = p.tsv("E4/tables/score_sensitivity.tsv")
    e = comparison[(comparison.scope == "platform") & (comparison.alpha == p.design["alpha"])]
    p.reuse("Extending each reference", [("changed the rejection rate", "changed individual-gene rejection")],
            extra=f" For summed scores the corresponding range across {e.difference.count()} evaluable "
            f"combinations was {pp(e.difference.min())} to {pp(e.difference.max())} points.",
            more="|E4/tables/score_sensitivity.tsv")
    p.heading("Detection above baseline varied by geometry")
    rates = p.tsv("revision/remedy/paired_rates.tsv")
    large = one(rates, scope="platform_size", study="original", platform="MERFISH/MERSCOPE",
                support="pair", effect=effect, size=max(p.design["sizes"]), null="N4", panel="intrinsic")
    p.add(f"Among {int(large.matched)} of {int(large.targets)} transferred PEtracer groups of "
          f"{int(large['size'])} cells, rejection by local matching increased from {pc(large.fpr,2)} "
          f"to {pc(large.detection,2)} after the {pc(effect,0)} spike across "
          f"{int(large.tests):,} intrinsic-gene tests. Scrambling rose from {pc(large.n0_fpr,2)} "
          f"to {pc(large.n0_detection,2)}. Matching gained {int(large.gained):,} calls and lost "
          f"{int(large.lost):,}. Its net increase exceeded that for scrambling by "
          f"{large.lift_gap*100:.2f} percentage points (section interval "
          f"{pp(large.lift_gap_low)} to {pp(large.lift_gap_high)}). These sections came from one mouse.",
          "revision/remedy/paired_rates.tsv|E1/tables/geometry_strata.tsv",
          "original, platform_size, largest PEtracer groups, intrinsic, N4 pair")
    cohort = one(p.tsv("revision/remedy/cohorts.tsv"), study="transfer")
    transfer = p.tsv("revision/remedy/paired_20.tsv").query("study=='transfer' and support=='pair'")
    a = one(transfer, null="N4", generator="fpp", panel="intrinsic")
    b = one(transfer, null="N4", generator="fpp", panel="score")
    c = one(transfer, null="N4", generator="fpp25", panel="score")
    p.add(f"On {cohort.targets:,} new {size}-cell groups in {cohort.sections} additional sections "
          f"from {int(a.units)} mice, no method met both point criteria for either panel under "
          f"either growth rule. For ordinary growth, matching detected {pc(a.detection)} of intrinsic "
          f"spikes against {pc(a.n0_detection)} for scrambling. Without spikes, matched sums rejected "
          f"{pc(b.fpr)} of the time for ordinary growth and {pc(c.fpr)} for dispersed growth. "
          "These additional sections had informed earlier analyses. Changing both tissue and "
          f"geometry prevents attribution of the performance difference to either alone. "
          f"Figure {p.images+1} restricts all comparisons to common placements.",
          "revision/remedy/cohorts.tsv|revision/remedy/paired_20.tsv|design.json",
          "transfer, both panels and generators, pair comparisons")
    p.figure("revision/remedy/paired_d2.png",
          f"Rejection and net gain after a {pc(effect,0)} spike on PEtracer (D2) groups shared by "
          "all methods. Each row group reports the matched denominator. Whiskers resample "
          "sections for the original shapes and mice for additional growth labels. The common "
          "subset can differ from pairwise comparisons in the text. Shading indicates the target "
          "band. Gain subtracts baseline rejection from post-injection rejection.",
          "revision/remedy/paired_d2.tsv|design.json", "all methods on shared support")




def known_law(p):
    p.heading("A reference distribution with the true sampling rule")
    folder = "revision/known_law/"
    cal = p.tsv(folder+"platform.tsv")
    matched = cal[cal.method == "known_law"]
    study = p.tsv(folder+"section.tsv").query("method=='known_law'")
    plan = p.json(folder+"manifest.json")
    coverage = p.tsv(folder+"coverage.tsv")
    if matched.unavailable.sum() or len(matched) != len(p.g2):
        raise ValueError("Check coverage of the known-law comparison")
    p.add(f"Replaying the exact placement process supplied a reference bank for all "
          f"{len(coverage)} section and size combinations. Of {coverage.requested.sum():,} "
          f"requests, {coverage.failed.sum():,} failed and {coverage.used.sum():,} successful "
          f"draws entered the banks. Pooled rejection ranged from {pc(matched.before_rate.min())} "
          f"to {pc(matched.before_rate.max())} by platform and from {pc(study.before_rate.min())} "
          f"to {pc(study.before_rate.max())} by section. Detection after a {pc(plan['effect'],0)} "
          f"spike remained modest (Table {p.tables+1}).",
          folder+"platform.tsv|"+folder+"section.tsv|"+folder+"coverage.tsv|"+folder+"manifest.json",
          "known_law, all available strata, baseline and spike")
    rows = [("Platform", "Reference", "Tests", "Baseline", "Injected", "Gained", "Lost", "Net (pp)")]
    for r in cal.itertuples():
        rows.append((r.platform.replace("/MERSCOPE", ""),
                     "Random cells" if r.method == "N0" else "Known rule",
                     f"{r.tests:,}", pc(r.before_rate,2), pc(r.after_rate,2),
                     f"{r.gained:,}", f"{r.lost:,}", pp(r.net_rate)))
    p.table("Testing identical summed scores with two different sampling rules",
            rows, folder+"platform.tsv", "paired N0 and known_law, pooled by test count")
    p.add("Both references compare group totals. The original primary test could also use ranks. "
          "Gained and lost count changes in rejection after injection. Net is the percentage-point "
          "change in the rejection rate. Each stratum shares a reference bank. These are descriptive "
          "frequencies conditional on that bank.", folder+"platform.tsv", "statistic and denominator", "note")
    p.add("A positive injection can move an initially depleted group towards the centre of a "
          "two-sided reference distribution. On Slide-tags, unrestricted rejection actually fell "
          "after injection. The known-rule comparison gives an idealized control for synthetic groups. "
          "It requires knowledge of the sampling process unavailable for a natural clone and cannot "
          "qualify as a correction under the protocol.",
          folder+"platform.tsv|gates/G3.json", "Slide-tags N0 transitions, scope of additional control")


def validation(p):
    p.heading("A regional comparison under independent pathology labels")
    ctl = p.json("revision/control/summary.json")
    s, t = ctl["primary"], ctl["adjacent"]
    p.add(f"The xenograft reference supplied a pooled expression matrix for the cell lines "
          f"{p.cite('D5Ref')}. In Perturb-map, the processed spot annotations tracked expression "
          "clusters, with no independent lesion identifiers and unambiguous controls. The sections "
          "also had too few tumour spots. Neither dataset could test retention of a known clone "
          "effect under a spatial reference distribution.",
          "revision/control/protocol_audit.json|E6/tables/retention.tsv", "both planned controls")
    p.add(f"The separate pathology comparison included {s['connective_spots']:,} connective "
          f"tissue spots and {s['invasive_spots']:,} invasive cancer spots. The stromal panel "
          f"was higher in connective tissue for {s['positive']} of {s['patients']} patients. "
          f"The paired mean difference was {signed(s['mean'])} counts per {ctl['scale']:,} "
          f"({signed(s['low'])} to {signed(s['high'])}, exact two-sided P = {s['two_sided_p']:.3f}). "
          f"With {t['connective_spots']} adjacent pairs in {t['patients']} patients the difference "
          f"was {signed(t['mean'])} ({signed(t['low'])} to {signed(t['high'])}). Both intervals "
          f"allow substantial differences in either direction (Figure {p.images+1}).",
          "revision/control/summary.json", "primary and adjacent analyses")
    p.figure("revision/control/compartment_control.png",
          f"Regional expression in {s['patients']} patients with histological annotations. "
          "Lines connect paired regions. The right panel shows within-patient differences, "
          "including the adjacent-pair sensitivity. Bars resample patients. The comparison "
          "assesses regional enrichment only.",
          "revision/control/patient_contrasts.tsv|revision/control/summary.json", "all patients, both contrasts")

    p.heading("Published coefficients agree despite a failed ordering criterion")
    c = p.tsv("revision/fidelity/agreements.tsv")
    a = one(c, reference="s26_lineage")
    b = one(c, reference="s26_spatial", observed="source_spatial_i")
    g = one(c, reference="s26_spatial", observed="e5_spatial")
    v = one(c, reference="release_lineage")
    data = p.tsv("revision/fidelity/targets.tsv")
    orig = one(p.tsv("E5/tables/fidelity.tsv"), study="D2")
    source = data.iloc[0]
    p.add(f"The protocol expected {source.gene} to have higher lineage autocorrelation and "
          f"lower spatial autocorrelation than both {data.gene.iloc[1]} and {data.gene.iloc[2]}. "
          "The published supplementary table itself shows the opposite spatial order. The "
          "protocol translated a qualitative description of spatial restriction into a strict "
          "between-gene comparison. That translation explains the failed fidelity criterion.",
          "revision/fidelity/targets.tsv|E5/tables/fidelity.tsv", "all target genes and planned ordering")
    p.add(f"Across {a.reference_genes} genes in the expanded tumour, {a.concordant} lineage and "
          f"{b.concordant} spatial coefficients matched the published table at its displayed "
          f"precision using the population in the released code. The maximum absolute difference "
          f"from the unrounded lineage file was {v.max_absolute:.2g}. The protocol spatial graph "
          f"restricted to {int(orig.spatial_cells):,} malignant cells within sections matched "
          f"{g.concordant} spatial coefficients. The code-based graph included {source.spatial_cells:,} "
          f"cells with at least one neighbour under a common tumour identifier and "
          f"{source.cross_section_edges:,} edges "
          f"between sections. These choices changed together (Figure {p.images+1}).",
          "revision/fidelity/targets.tsv|revision/fidelity/agreements.tsv|E5/tables/fidelity.tsv",
          "S26 versus e5 and source, unrounded release, graph populations")
    p.figure("revision/fidelity/agreement.png",
          f"Numerical audit of PEtracer in one tumour. The left panel shows the published "
          f"coefficients for the target genes. The right panel compares spatial estimates for "
          f"{a.reference_genes} genes with the published table. The dashed line marks half a "
          "rounding step. Genes share cells and are not independent biological samples.",
          "revision/fidelity/targets.tsv|revision/fidelity/agreement_curve.tsv", "all coefficients")
    calls = pd.read_parquet(p.results/"E5/tables/calls.parquet")
    primary = calls[calls.primary]
    wide = calls[~calls.primary]
    if (primary.original_call & primary.selected_call).any():
        raise ValueError("Check the wording of local retention")
    p.add(f"Our permutation reconstruction involved {int(orig.lineage_cells):,} lineage-labelled "
          f"cells in {int(orig.sections)} sections and {int(orig.matched_pairs):,} local pairs. "
          f"The unrestricted procedure called {int(primary.original_call.sum())} genes. "
          "These calls were not supported by this analysis under a geometry-preserving null "
          f"based on local swaps. Restricting to higher site coverage gave "
          f"{int(wide.original_call.sum())} unrestricted calls and "
          f"{int((wide.original_call & wide.selected_call).sum())} retained calls.",
          "E5/tables/calls.parquet|E5/tables/fidelity.tsv", "original and selected calls in each confidence group")
    p.add("The released plotting code used a normal approximation. The permutation calls here "
          "are a separate reconstruction. Because fidelity failed the fixed rule and no spatial "
          "method qualified, the hypothesis about changes to published discoveries was not "
          "evaluable. Local swaps can remove genuine variation when ancestry and location coincide.",
          "E5/tables/source_audit.tsv|gates/G3.json|gates/G4.json", "tail calculation, null selection and H5")


def discussion(p):
    p.heading("Discussion", "h2")
    p.add("Two features of spatial sampling matter for interpretation. First, cells that can "
          "accommodate a transferred shape can have consistently different expression from the "
          "rest of the section. Second, plausible placements can vary more than random groups "
          "because their members experience similar conditions. A standard error adjustment "
          "aimed only at the second problem leaves the first in place. The depletion in "
          "Slide-tags illustrates why the direction of a difference is as informative as its frequency.",
          "revision/selection/platform.tsv|revision/scores/platform.tsv", "raw and fractional score comparisons")
    p.add("Marker aggregation amplified the difference between placement rules even after the "
          "same genes entered each comparison. Pooling can reduce independent counting noise "
          "while retaining shared gradients. Individual sparse genes can also have conservative "
          "discrete tests. The data do not distinguish these explanations. Dividing by total "
          "counts changes the question to relative expression, which still depends on composition.",
          "revision/scores/platform.tsv|revision/scores/sources.tsv", "matched panels, individual and fractional scores")
    p.add(f"Nuclear restriction reduced rejection in aggregate, and depth alone produced a "
          f"decline. Slide-tags profiles nuclei after spatial tagging {p.cite('Russell')}. Its "
          "strong positional effect is hard to attribute solely to transcript assignment across "
          "imaged cell boundaries. Different tissues, assays and marker panels preclude a direct "
          "causal comparison. A foreign marker can reflect genuine co-expression or an annotation error.",
          "revision/scores/depth.tsv|EL/protocol_references.tsv|gates/G2.json", "Xenium thinning, Russell and H3")
    p.add(f"Errors in a comparison of one group with a background cannot be transferred directly "
          f"to barcode-based clone scores {p.cite('Kinsler')} or phylogenetic autocorrelation "
          f"{p.cite('Koblan')}. Molecule reassignment {p.cite('Mitchel')}, modelling spatial "
          f"dependence {p.cite('Vasconcelos')} and joint estimation of lineage and position "
          f"{p.cite('Weine')} address related questions. A practical complement is to apply the "
          "intended analysis to synthetic groups with the same placement constraints on the same "
          "section. Record the regions they sample and test the actual endpoint, including any "
          "aggregation or filtering.",
          "EL/bibliography.tsv|design.json", "comparison of research questions, Weine abstract only")
    p.heading("Limitations")
    p.add("Only one imaging study supplied lineage templates. Clades can be nested and sections "
          "can share animals. The primary shapes differ in biological definition. A successful "
          "placement selects a feasible region and can omit large parts of tissue. An interval "
          "based on placements or a few related sections cannot establish reproducibility across "
          "patients. Estimates from different assays also confound specimen identity and annotation.",
          "E1/tables/geometry_strata.tsv|revision/shapes/templates.tsv|revision/scores/overlap.tsv",
          "coverage and clustering")
    p.reuse("Discrete p-values")
    p.add("Simulation parameters were chosen and the matched simulation test knew the growth "
          "rule. In measured tissue, spikes were added after molecule assignment and therefore "
          "escaped misassignment. Detection can "
          "therefore be optimistic. A highly selective matching procedure may also condition away "
          "biology. Neither the regional comparison nor the injected counts validate retention "
          "of a known clone effect in tissue. No general correction can be recommended from these data.",
          "design.json|revision/control/summary.json|revision/remedy/paired_20.tsv",
          "scope of synthetic and regional controls")
    p.add("The original design was fixed by one party. The follow-up analyses used knowledge of "
          "the primary results. Marker panels derived from tissue interiors can retain tissue "
          "gradients. Transferred cell types and lineage labels can carry spatially correlated "
          "error, including barcode spillover or local pooling. SpaceBar counted perinuclear "
          "transcripts. File formats, access restrictions, software and the timing budget limited "
          "comparisons. Some literature assessments relied on abstracts, including SOUR. Dataset "
          "investigators were not consulted.",
          "admission.tsv|EL/bibliography.tsv|EL/protocol_references.tsv|E3/tables/scale.json",
          "eligibility, assay limitations, source scope and schedule")
    p.heading("Conclusions", "h2")
    p.add("A group can look transcriptionally distinctive because of where it fits. Summed "
          "markers were particularly sensitive to this problem. Report feasibility alongside "
          "rejection and detection, and check both the centre and spread of the reference "
          "distribution. A clone confined to one region cannot separate ancestry from location. "
          "Independent occurrences of the same lineage across regions are especially valuable.",
          "gates/G2.json|revision/selection/platform.tsv|revision/grid/summary.tsv",
          "conditional interpretation and recommendations")


def endmatter(p):
    p.heading("Abbreviations", "h2")
    p.add("AI, artificial intelligence. MERFISH, multiplexed error-robust fluorescence in situ "
          "hybridization. RNA, ribonucleic acid. LIANA, ligand–receptor analysis framework. "
          "T denotes a test and N a reference method.", "design.json|EL/protocol_references.tsv",
          "terms used for technologies and analysis", "note")
    p.heading("Declarations", "h2")
    p.heading("Ethics approval and consent to participate")
    p.add("The analysis used public processed human and animal data. There was no new recruitment, "
          "sample collection, animal experiment or participant contact. Source studies describe "
          "their own approvals. No separate determination of review requirements for this secondary "
          "analysis is claimed.", "admission.tsv|revision/control/sources.tsv", "secondary use")
    p.heading("Consent for publication")
    p.add("No identifiable participant information is presented.",
          "revision/control/summary.json|admission.tsv", "aggregate reporting")
    p.heading("Availability of data and materials")
    p.add("The references identify source studies and dataset releases, including repositories "
          "screened for eligibility. The lung analysis used annotations from the Dong collection "
          "to transfer cell types. The processed arrays from Wang and colleagues were converted "
          "to section matrices. PEtracer coordinates and lineage labels supplied the templates. "
          f"The KP-Tracer data came from the versioned Zenodo record {p.cite('D4')}. "
          "For records carrying a Creative Commons Attribution licence, terms are available at "
          "https://creativecommons.org/licenses/by/4.0/.",
          "revision/references/datasets.tsv|admission.tsv", "dataset attribution, transformations and rights")
    p.add("The local reproducibility package includes the Python source, configuration, pinned "
          "environment, gate records, figure data, follow-up analyses and claim provenance. "
          "The source directory contains the computational procedures. Results are grouped by "
          "experiment, with follow-up tables in results/revision. Downloaded datasets are excluded from "
          "redistribution pending rights checks. No public archive of the new code and outputs "
          "has been deposited.", "versions.txt|design.json", "software, provenance and release status")
    p.reuse("Analysis packages included")
    replay = p.json("revision/rebuild/verification.json")
    comparison = p.tsv("revision/rebuild/comparison.tsv")
    gates = comparison.table.str.startswith("gates/")
    other = p.json("revision/rebuild/ancillary.json")
    if not replay["verified"] or not comparison.agreement.all():
        raise ValueError("Check replay findings")
    p.add(f"A clean Windows checkout reproduced the original benchmark from {replay['raw_files']:,} "
          f"checksum-verified files, archived admission records and the fixed schedule "
          f"({other['schedule']['level']}). The run used the existing pinned environment and a "
          "local interpreter for the Makefile recipes. All "
          f"{int((~gates).sum())} prespecified comparison tables and {int(gates.sum())} decision "
          "records agreed, including every group membership. Ancillary numerical differences "
          "were at floating-point precision. We ran and tested the subsequent analyses separately.",
          "revision/rebuild/verification.json|revision/rebuild/comparison.tsv|revision/rebuild/ancillary.json",
          "primary reconstruction, paired fields, ancillary diagnostics")
    p.heading("Competing interests")
    p.add("Individual declarations are unavailable in this anonymous version.",
          "design.json", "disclosure status")
    p.heading("Funding")
    p.add("Funding information was unavailable for this version.", "design.json", "disclosure status")
    p.heading("Authors’ contributions")
    p.add("No individual contributions or final approvals are attributed in this anonymous version.",
          "design.json", "disclosure status")
    p.heading("Acknowledgements")
    p.add("We acknowledge the investigators and data contributors who made their processed "
          "measurements and annotations accessible.", "revision/references/datasets.tsv", "source credits")
    p.heading("Use of artificial intelligence")
    p.add("An autonomous AI system interpreted the supplied research protocol, planned follow-up "
          "analyses, wrote and ran code, evaluated results, generated figures from computed data, "
          "and drafted, critically reviewed and revised the manuscript. Automated checks included "
          "numerical comparisons and reproducibility tests. No human scientific review, independent "
          "peer review or approval of this version has taken place.",
          "design.json|revision/scores/verification.tsv|revision/fidelity/agreements.tsv",
          "scope of AI use and checks")
    p.references()


def compose(root):
    p = Paper(root)
    for section in (opening, methods, substrate, primary, selection, shapes, mechanisms, remedies,
                    known_law, validation, discussion, endmatter):
        section(p)
    return p


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--proofs", action="store_true", help="also save per-page PNG proofs in data")
    args = parser.parse_args()
    compose(Path(__file__).resolve().parents[2]).export(args.proofs)
