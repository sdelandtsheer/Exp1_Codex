# Staging the SPACECLONES input caches

Paths below are relative to the repository root. Start with a Git checkout containing both frozen study trees, the [design lock](design/lock.json) and the committed tables. Git excludes downloaded data, section matrices and local checkpoints. The [joint driver](run.py) fetches the new breast specimens at the start of the benchmark. It expects the historical inputs described below to be in place already.

## What each stage needs

| Stage | Files to stage locally |
|---|---|
| `benchmark` | 18 historical H5ADs and 16 HER2ST files. The 34 new breast files can be fetched automatically or staged in advance. |
| `regions` | 17 D6 files. The historical E1, E6, R1 and R3 tables are in the checkout. |
| `extensions` | The completed benchmark's local masks and tables, breast files, S2 section inputs and four S2 raw files for the eligibility audit. |
| `all` | The union of these inputs. Stage them before starting. |

Keep the tracked historical files and `integration/archive/` untouched. The only paths used for local data are ignored directories. Use your own lawfully accessible copies or public, anonymous downloads. Follow the [operating contract](../SPACECLONES_PROJECT.md), [source records and licence flags](../spaceclones/results/admission.tsv) and the original providers' terms. A missing licence statement does not grant redistribution rights. Keep raw files and restricted derivatives out of Git and other deposits. Never run software from downloaded deposits or deserialize executable formats.

## Historical section matrices for the benchmark

The [loader](tissue.py) reads `spaceclones/data/processed/<dataset>/<section>.h5ad`. Copy the following files from an existing verified Codex cache, preserving these directory names. Append `.h5ad` to **each** section identifier. The source links point to the historical file manifests.

| Dataset directory | Section identifiers |
|---|---|
| [S1](../spaceclones/results/DATA/tables/S1_manifest.tsv) | `GSM9509134`, `GSM9509135`, `GSM9509136`, `GSM9509137`, `GSM9509139` |
| [S2](../spaceclones/results/DATA/tables/S2_manifest.tsv) | `GSM7780153`, `GSM7780154` |
| [D2](../spaceclones/results/DATA/tables/D2_manifest.tsv) | `M1-1`, `M2-1`, `M3-1`, `M3-2`, `M3-4` |
| [D4](../spaceclones/results/DATA/tables/D4_manifest.tsv) | `B94_04`, `B94_20`, `B99_22`, `L1_Puck1` |
| [S4](../spaceclones/results/DATA/tables/S4_manifest.tsv) | `GSM8513815` |
| [D7](../spaceclones/results/DATA/tables/D7_manifest.tsv) | `GSM8979564` |

Fourteen files supply the context sections. Another four D2 files supply the spatial scales for the M2 and M3 clade templates. The two template banks already reside in the [Codex](../spaceclones/results/E1/tables/shape_templates.parquet) and [Claude](archive/Exp1_Claude/spaceclones/results/E1/tables/shape_templates.parquet) results. No Claude matrix cache is needed. The 18 original H5AD files together occupy approximately 1.32 GB. Preserve observation and gene order, raw counts in `X`, `obs/eligible`, `obs/cell_type`, `obsm/spatial` and the S1/S2 `layers/nuclear`. A generic AnnData conversion of a public matrix will usually lack these fields or change cell ordering.

### If only the historical raw cache is available

1. Prepare a **separate disposable checkout** of the same revision with its historical Python environment and parent toy files. The [original instructions](../spaceclones/README.md) and [clean reconstruction record](../spaceclones/reports/revision/rebuild.md) describe the historical setup. The original controller writes results, logs and state, so use it only in the disposable copy.
2. Supply that copy's `spaceclones/data/raw/<dataset>/` directories, including each `MANIFEST.tsv`. The [staging utility](../spaceclones/tools/rebuild_inputs.py) accepts the existing raw directory and a new, absent destination directory. It verifies sizes and SHA-256 while copying. Compare the source manifests to the frozen [admission manifests](../spaceclones/results/DATA/tables/). A complete historical raw replay used about 23.75 GB before processing. Allow additional working space.
3. In the disposable copy's `spaceclones/` directory, `python run.py --rebuild --until DATA` reruns setup, the toy regression and admission, including other historically admitted datasets. An ordinary resume can skip admission because the checked-in study is complete. Preserve the recorded sampling plans and nuclear inputs. Check the DATA step and logs for failures. Copy just the listed H5ADs into the joint checkout's ignored cache.

Without a raw cache, the historical loaders can attempt anonymous acquisition in that separate checkout. Live file lists, metadata, availability and range support can change. Some archives require large partial reads. Verify against the pinned versions before using the output. The [historical replay](../spaceclones/reports/revision/rebuild.md) tested reconstruction from cached bytes, not present-day network availability. D6 failed the historical eligibility threshold, so prepare its files separately even after rebuilding admitted datasets.

### Check the 18 staged files

Run this read-only Python check from the repository root. It compares exact file hashes with the Codex rows of the [section audit](audit/sections.tsv).

```python
import csv
import hashlib
import json
from pathlib import Path

locked = json.loads(Path("integration/design/lock.json").read_text(encoding="utf-8"))
keys = {k for k, _, _, split in locked["sections"] if split == "context"}
keys.update("D2/" + s for s in ("M2-1", "M3-1", "M3-2", "M3-4"))
with Path("integration/audit/sections.tsv").open(encoding="utf-8-sig") as f:
    pins = {r["dataset"] + "/" + r["section_id"]: r["processed_sha256"]
            for r in csv.DictReader(f, delimiter="\t") if r["study"] == "Codex"}
for key in sorted(keys):
    path = Path("spaceclones/data/processed") / (key + ".h5ad")
    with path.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != pins[key]:
            raise ValueError(f"Check rebuilt file {path}")
print(f"Verified {len(keys)} section files")
```

Different HDF5 encodings can produce different file hashes. For a rebuilt file, compare the ordered barcode, eligibility, coordinate and count digests using `local(path)` in [audit/sections.py](audit/sections.py) against the same audit row. Also check cell types and nuclear counts against the verified source and compare section fingerprints with the archived [benchmark section table](results/sections.tsv). Record any unresolved mismatch. The run signature guards against changes during a replay and cannot establish historical equivalence by itself.

## Additional benchmark inputs

**HER2ST.** The pathology probe reads `spaceclones/data/revision/control/`. For each of `A1`, `B1`, `C1`, `D1`, `E1`, `F1`, `G2` and `H1`, stage both `<id>.tsv.gz` and `<id>_labeled_coordinates.tsv`. Copy these 16 files or retrieve their exact `url` entries from the [control source manifest](../spaceclones/results/revision/control/sources.tsv), preserving `name`, `bytes` and `sha256`. Keep compressed files compressed. The [probe](probes.py) checks SHA-256 and applies exclusions only after reading the inputs. These files belong to the [journal extension](../spaceclones/reports/revision/REPRODUCE.md) and are absent from a primary DATA rebuild.

**Breast evaluation and training.** [Acquisition notes](design/acquisition.md) explain the selection of GSM9509156–GSM9509172. The [fetcher](fetch.py) populates `integration/local/geo/` with one `*_cell_feature_matrix.h5` and one `*_cells.parquet.gz` per accession. For offline use, stage the exact 34 names and byte sizes in [accessions.tsv](design/accessions.tsv) and verify [SHA-256](design/geo_sha256.tsv). Avoid duplicate files matching a sample prefix. These breast files are separate from the historical S1 lung cache.

## Regions and extensions

**D6 regions.** Use the 17 exact files in [the D6 manifest](regions/tables/inputs.tsv). The [regional loader](regions/d6.py) reads `spaceclones/data/raw/D6/` by default. Alternatively, `python -m integration.regions.fetch` from the repository root stages or verifies them in `integration/regions/data/D6/`. For offline staging there, copy all 17 files before invoking the fetcher. A successful verification creates `.verified`, giving this directory priority over the historical cache. The series file list and all four scale-factor files are included in the hash check. See the [regional guide](regions/README.md).

**S2 eligibility.** The [post hoc audit](eligibility/README.md) needs the four files in [eligibility/inputs.tsv](eligibility/inputs.tsv). It checks `spaceclones/data/raw/S2/` first and falls back per missing file to `integration/eligibility/data/`. Keep the two supervised CSVs gzipped. For the other two rows request the exact inclusive byte range in the `version` column from the corresponding ZIP URL, using the HTTP `Range` header. The ranges are `bytes=49011019-60650559` for GSM7780153 and `bytes=35424050-43869552` for GSM7780154. Require HTTP 206 with a matching `Content-Range`. Save the returned bytes under the listed `.bin` names. If a verified full ZIP is already available locally, read the equivalent zero-based slice through the last byte inclusive. The ranges include the local ZIP header and trailing bytes. Extracting only the HDF5 member will fail the hash check.

The other extensions consume benchmark outputs including mask arrays under `integration/local/jobs/`. Generate them with the same benchmark run. Keep inputs stable after the driver creates `integration/local/signature.json`. Adding extra D2 H5ADs or control tables can change that signature. Use a fresh replay directory if the input set changes.

## If a source cannot be recovered

Prefer a verified local copy of the exact source version. If unavailable, record the missing accession, name and affected stage. Do not silently substitute another section, recompute a new gate, remove a planned sample or update the reference hashes. The regional run is independent of the historical H5ADs. The S2 eligibility audit can also run separately with its four raw files and the committed audit and M1 tables. The paper and consistency checks can use the committed tables when fresh computation is blocked. Describe this as an archived-results check and identify any stage that could not be recomputed.
