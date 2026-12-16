"""Archive the method parameters that supplement the run's configuration.

The report may be rebuilt in an isolated results directory. Use package
constants and the archived configuration, never the original checkout.
"""
import csv
import json
import math
from pathlib import Path

from . import sim_reference as toy


def read_design(path: Path) -> dict:
    """Extend finalise.metadata and read back the exact file cited by the paper."""
    spec = json.loads(path.read_text(encoding="utf8"))
    cfg = spec["config"]
    a = cfg["analysis"]
    # Appendix A. The regional probabilities and count means are literals in
    # sim_reference.make_tissue and sim_reference.main, not fitted quantities.
    spec["lattice"] = dict(
        height=toy.H, stroma_fraction=toy.STROMA_FRAC, island_sigma=toy.SIGMA,
        regional_sigma=8, regional_intercept=.20, regional_slope=.10,
        regional_clip=[.02, .38], stroma_mean=20, epithelial_means=[2, 0],
        gene_counts=sorted({n for n, _ in toy.GENES}), transfers=toy.RHOS,
        min_component=toy.NMAX + 50, passage_mean=1, neighbours=len(toy.NB),
    )
    # Fixed protocol values absent from config.yaml, together with the
    # implementation choices in census, benchmark, interactions and reanalysis.
    spec["measurement"] = dict(
        min_eligible=1000, min_clone=10, clade_targets=[25, 100, 400],
        d2_reference_types=3, d2_reference_min=200,
        lineage_days=10, spatial_radius_um=100,
        excluded_section="M3-3", local_swap_probability=.5,
    )
    fidelity = path.parent / "E5/tables/fidelity.tsv"
    if fidelity.is_file():
        with fidelity.open(encoding="utf8", newline="") as stream:
            row = next((r for r in csv.DictReader(stream, delimiter="\t") if r["study"] == "D2"), None)
        if row:
            spec["measurement"].update(lineage_draws=int(row["draws"]),
                                       lineage_threshold=float(row["threshold"]),
                                       fidelity_target=row["target"])
    screen = spec["screen"] = dict(
        clones=200, size=100, rejection_band=[.03, .07], strict_alpha=.01,
        dispersed=[.25, .50], max_far_fraction=.10, far_distance_multiplier=2,
        intrinsic_strata=3, t3_ratio=2, t3_alpha=.01,
        t5_max_pools=5, t7_min_neighbours=5, t7_library=10000,
        section_bootstrap_min=3,
    )
    # Use the actual ladder, including a reduced grid in a synthetic test.
    scale = path.parent / "E3/tables/scale.json"
    if scale.exists():
        from .benchmark import LEVELS
        level = json.loads(scale.read_text(encoding="utf8"))["level"]
        sizes, generators, masks, limit = LEVELS[level]
        screen["schedule"] = dict(
            level=level, sizes=sizes, generators=generators, masks=masks,
            max_sections=limit, grouping="platform" if level == "L1" else "dataset and platform",
        )
    # T2 doubles the smaller tail. T3 uses the upper tail and a strict
    # Bonferroni inequality, so equality already makes a call impossible.
    spec["resolution"] = dict(
        extended_draws=2 * (spec["draws"] + 1) - 1,
        t2_floor=2 / (a["t2_draws"] + 1),
        t3_floor=1 / (a["t3_shuffles"] + 1),
        t3_first_unreachable=math.ceil(screen["t3_alpha"] * (a["t3_shuffles"] + 1)),
    )
    # Section 11.2. These thresholds describe the frozen decisions. They
    # never determine which calculations to perform in the report compiler.
    spec["rules"] = dict(
        min_members=25, compact=.5, diffuse=.2, datasets=2,
        min_size=100, inflation=.15, acceptable=.075, platforms=2,
        mechanism_support=2, mechanism_zero=0,
        calibration=[.03, .07], approximate=[.02, .10],
        power_size=100, power_effect=.20, retention=.50,
        min_calls=5, loss=.25, stable=.10,
    )
    path.write_text(json.dumps(spec, indent=2, allow_nan=False), encoding="utf8")
    return json.loads(path.read_text(encoding="utf8"))
