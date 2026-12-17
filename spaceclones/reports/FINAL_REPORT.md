# SPACECLONES run report

Outcome **COMPLETE_W**. The protocol selected direction **W**. On MERFISH/MERSCOPE, summed marker tests rejected the null in 18.4% of comparisons (95% interval 12.1%–30.2%).

[Article (PDF)](MANUSCRIPT.pdf) · [Article (Markdown)](MANUSCRIPT.md) · [Claim ledger](claims.tsv) · [Handover](HANDOVER.md)

## Execution

| step     | status       |   attempts |   core_hours | note                                                                                                                                                                  |
|:---------|:-------------|-----------:|-------------:|:----------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| SETUP    | done         |          1 |    0         | See ENVIRONMENT.md                                                                                                                                                    |
| E0       | done         |          1 |    0.1319    | Conservative reference wall plus measured port CPU. See checks.tsv.                                                                                                   |
| DATA     | done         |          1 |   12.13      | 12 admission decisions (conservative CPU bound for concurrent admission)                                                                                              |
| G0       | done         |          1 |    4.774e-05 | FULL                                                                                                                                                                  |
| E1       | done         |          1 |    0.00247   | 166 primary clone records                                                                                                                                             |
| G1       | done         |          1 |    1.302e-05 | transplant                                                                                                                                                            |
| E2       | done         |          1 |    0.01073   | 23 sections with evaluable foreign signals                                                                                                                            |
| E3       | done         |          1 |    2.386     | L2, 33 sections. See omissions and instrument diagnostics.                                                                                                            |
| G2       | done         |          1 |    0.0002127 | full                                                                                                                                                                  |
| EL2      | done         |          1 |    0         | See archived searches and screening log                                                                                                                               |
| E4       | done         |          1 |    2.967     | 33 sections, none. 19800 E4-only step 2 masks requested. Method priority under budget pressure: False. See coverage.tsv and failures.tsv. N5 not run.                 |
| G3       | done         |          1 |    0         | N4 exploratory                                                                                                                                                        |
| E5       | done         |          1 |    0.07755   | PEtracer M3-T1, test and paired local sensitivity                                                                                                                     |
| E6       | skipped      |          1 |    0         | No qualifying real positive control                                                                                                                                   |
| G4       | done         |          1 |    0         | skip                                                                                                                                                                  |
| EL4      | done         |          1 |    0         | See archived searches and screening log                                                                                                                               |
| E7       | skipped      |          0 |    0         | Gate conditions unmet                                                                                                                                                 |
| EXTENDED | done         |          1 |    0.1428    | B=199 vs 399 on 2453 released primary masks, 10995/12265 matched mask-method pairs in 246.4 s. Rates conditional on matched masks. See draw_sensitivity_failures.tsv. |
| SOURCE   | done         |          1 |    0.001172  | Post hoc PEtracer population check on 104218 cells. No gate changed.                                                                                                  |
| FINALISE | report build |          1 |    0         |                                                                                                                                                                       |

Scale selection in [pilot results](../results/E3/tables/scale.json). {'level': 'L2', 'seed': 20261215, 'pilot': 'M1-1', 'pilot_seconds': 139.2293909001164, 'lr_seconds': 0.7924682998564094, 'projected_seconds': {'L3': 604420.0406114184, 'L2': 127289.55233622857, 'L1': 11088.857469179658}, 'remaining_seconds': 471896.14848360035}

50 tests passed in the working checkout and in a clean Git export of commit 5205bb4 using the same pinned environment. The synthetic interaction test emitted three LIANA view warnings. GNU Make is unavailable. A clean reconstruction from raw inputs has not been verified.

# Computing environment

Windows-11-10.0.22631-SP0 · Python 3.13.18 · 12 logical processors  
RAM 17009004544 bytes · Free disk 88153845760 bytes  
GPU NVIDIA GeForce RTX 2060, 6144 MiB · Rscript absent

## Resolved packages

    Deprecated==3.0.1
    FlowIO==0.9.13
    ImageIO==2.38.2
    Jinja2==3.1.6
    MarkupSafe==3.0.4
    PIMS==0.6.0
    PyYAML==6.0.5
    Pygments==2.21.0
    aiohappyeyeballs==2.7.1
    aiohttp==3.14.5
    aiosignal==1.4.0
    anndata==0.14.0
    annotated-types==0.8.0
    annsel==0.1.3
    array-api-compat==1.16.0
    attrs==26.1.0
    botocore==1.45.1
    certifi==2026.11.20
    charset-normalizer==3.5.3
    click==8.5.1
    cloudpickle==3.1.3
    colorama==0.4.6
    colorcet==3.2.1
    contourpy==1.4.0
    cycler==0.12.1
    dask-image==2026.5.0
    dask==2026.11.0
    datashader==0.19.1
    distributed==2026.11.0
    donfig==0.8.1.post1
    fast-array-utils==1.6.0
    fonttools==4.69.1
    formulaic==1.2.2
    frozenlist==1.8.0
    fsspec==2026.1.0
    geopandas==1.2.1
    google-crc32c==1.9.1
    h5py==3.16.0
    idna==3.22
    imagecodecs==2026.11.11
    iniconfig==2.3.1
    interface_meta==2.0.1
    jmespath==1.1.0
    joblib==1.6.0
    kiwisolver==1.5.1
    lazy-loader==0.6
    legacy-api-wrap==1.5
    liana==2.1.2
    llvmlite==0.50.0
    locket==1.0.0
    markdown-it-py==4.3.0
    matplotlib==3.11.2
    mdurl==0.1.2
    mizani==0.14.6
    more-itertools==11.2.1
    msgpack==1.2.4
    msgspec==0.23.0
    mudata==0.4.2
    multidict==7.3.0
    multipledispatch==1.0.0
    multiscale_spatial_image==2.0.3
    narwhals==2.31.0
    natsort==8.4.0
    networkx==3.7
    numba==0.68.1
    numcodecs==0.17.1
    numpy==2.5.3
    ome-types==0.7.0
    ome-zarr-models==1.9.1
    ome-zarr==0.21.0
    packaging==26.4
    pandas==3.1.2
    param==2.5.0
    partd==1.4.2
    pathlib_abc==0.5.2
    patsy==1.0.3
    pillow==13.0.0
    platformdirs==4.15.1
    plotnine==0.15.9
    pluggy==1.7.0
    pooch==1.9.0
    propcache==0.5.4
    psutil==7.2.2
    pyarrow==26.0.1
    pycea-lineage==0.4.0
    pyct==0.6.0
    pydantic-extra-types==2.11.1
    pydantic-settings==2.16.4
    pydantic-zarr==0.10.0
    pydantic==2.14.4
    pydantic_core==2.50.5
    pynndescent==0.8.0
    pyogrio==0.13.0
    pyparsing==3.3.3
    pyproj==3.8.0
    pytest==9.2.0
    python-dateutil==4.0.0
    python-dotenv==1.2.4
    rangehttpserver==1.4.0
    readfcs==2.1.1
    requests==2.34.2
    rich==15.0.0
    s3fs==0.4.2
    scanpy==1.13.1
    scikit-image==0.26.0
    scikit-learn==1.10.0
    scipy==1.18.1
    scverse-misc==0.1.10
    seaborn==0.13.2
    session-info2==0.4.2
    session_info==1.0.1
    shapely==2.2.0
    slicerator==1.1.0
    sortedcontainers==2.4.0
    spatial_image==1.2.3
    spatialdata-io==0.7.2
    spatialdata==0.9.0
    statsmodels==0.15.0
    stdlib-list==0.12.0
    tabulate==0.10.0
    tblib==3.2.2
    threadpoolctl==3.8.0
    tifffile==2026.12.12
    toolz==1.2.0
    tornado==6.6.2
    tqdm==4.70.2
    transformnd==0.9.2
    treedata==0.4.0
    typing-inspection==0.4.5
    typing_extensions==4.16.0
    tzdata==2026.6
    umap-learn==0.6.0
    universal_pathlib==0.3.11
    urllib3==2.8.1
    wrapt==2.5.2
    xarray-dataclass==3.0.0
    xarray-spatial==0.10.20
    xarray==2026.12.0
    xmltodict==1.1.1
    xsdata==26.12
    yarl==1.25.1
    zarr==3.4.2
    zict==3.0.0


## Dataset admission

| dataset   | status              | reason         | flags                                                        | platform                        | source                                                                                              | version                                  | licence                                                    |   sections |   cells |   eligible | eligible_population                                             |   clones | checks                                                                                                                                                                                                                                                                                                                                               |
|:----------|:--------------------|:---------------|:-------------------------------------------------------------|:--------------------------------|:----------------------------------------------------------------------------------------------------|:-----------------------------------------|:-----------------------------------------------------------|-----------:|--------:|-----------:|:----------------------------------------------------------------|---------:|:-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| D1        | rejected            | missing_counts |                                                              | seqFISH                         | https://github.com/grantkinsler/SpatialBarcodes; https://www.nature.com/articles/s41592-025-02968-w | bde5a854a5115114999c464e9cbd61e4f32df6cc | none stated                                                |            |         |            |                                                                 |          | 11 tumour CSVs (71968 bytes), clone/space scores, region summary and single-clone annotation. No tumour cell-by-gene matrix. In vitro data are a different experiment. Paper supplements list scores and panel information. Clone cutoff in source text = 25 cells.                                                                                  |
| D2        | admitted            |                |                                                              | MERFISH/MERSCOPE                | 10.6084/m9.figshare.28473866.v1; GSE290975                                                          | 1                                        | none stated                                                |          9 |  514676 |     218402 | Malignant                                                       |       19 | M1/M2 5/5 sections, 368722/368722 cells. M3 10061/10061 tree leaves. Counted seeded tumours within sections. Latest M3 file ID used; raw counts, spatial coordinates and subtype annotations from the tracing objects.                                                                                                                               |
| S1        | admitted_with_flags |                | celltype_transferred,first_eight_by_size_rule,small_sections | Xenium                          | GSE311609; CELLxGENE bd552f76-1f1b-43a3-b9ee-0aace57e90d6                                           | See MANIFEST.tsv                         | GEO none stated; Dong et al. CELLxGENE reference CC BY 4.0 |          8 |  659910 |      67986 | malignant                                                       |          | Correlation to broad-type centroids from matched study snRNA-seq. Tissue-level reference. No per-donor matching.                                                                                                                                                                                                                                     |
| S5        | rejected            | access         |                                                              |                                 | http://pklab.org/peterk/cellAdmix/                                                                  |                                          | none stated                                                |            |         |            |                                                                 |          | Web challenge on processed data listing; no script executed                                                                                                                                                                                                                                                                                          |
| D4        | admitted_with_flags |                | no_clone_labels,nominal_pixel_scale,unpaired_tumours         | bead array,Slide-tags           | 10.5281/zenodo.19771804                                                                             | 19771805                                 | cc-by-4.0                                                  |         49 | 2312024 |    1052200 | tumour-positive beads; annotated malignant states on Slide-tags |        0 | Slide-seq 44/44 and Slide-tags 5/5 arrays. Tumour IDs are local to pucks. Shared mouse does not establish a tumour match. No released subclone labels. No tumour with two lineageGrp values supported by 100 tumour-positive beads each. Slide-seq uses nominal pixel scales. Slide-tags x_um/y_um coordinates verified. Dropouts have no positions. |
| D3        | rejected            | missing_counts |                                                              | bead array                      | GSE327939; GSE326431; GSE327687                                                                     |                                          | none stated                                                |            |         |            |                                                                 |          | 8 allele/lineage tables. No spatial expression matrix or coordinates.                                                                                                                                                                                                                                                                                |
| D5        | admitted_with_flags |                | no_celltypes,no_clone_labels                                 | bead array                      | GSE309560; GSE309537                                                                                |                                          | none stated                                                |          9 |  283559 |     283559 | all positioned beads                                            |        0 | RDS allele objects excluded. 0 unmatched or ambiguous CSV bead positions excluded. Xenograft scRNA matrix is pooled. No separate cell line samples listed.                                                                                                                                                                                           |
| S2        | admitted_with_flags |                | reference_in_situ,some_sections_untyped                      | Xenium                          | GSE243168, GSE243275                                                                                | See MANIFEST.tsv                         | none stated                                                |          3 |  428804 |     239832 | all, malignant                                                  |          | First two replicates have supervised annotations. Flex counts lack matched cell-type labels. Remaining section untyped.                                                                                                                                                                                                                              |
| S3        | admitted_with_flags |                | no_celltypes                                                 | CosMx, MERFISH/MERSCOPE, Xenium | GSE308145, GSE308146, GSE308147, GSE308148; doi:10.5281/zenodo.16848917                             | See MANIFEST.tsv                         | cc-by-4.0                                                  |         18 | 4386999 |    4386999 | all                                                             |          | Matched GEO sample metadata with author-deposited processed H5AD by year, assay, panel and slide. No cell-type labels in matched Flex matrix series.                                                                                                                                                                                                 |
| D6        | rejected            | too_small      |                                                              | Visium                          | GSE193460                                                                                           |                                          | none stated                                                |          4 |    6363 |       2616 | tumor spots                                                     |       20 | Observed 4/4 sections. Eligible tumour spots by section 540, 639, 713, 724. Lesion phenotypes recorded excluding periphery.                                                                                                                                                                                                                          |
| S4        | admitted_with_flags |                | first_eight_by_size_rule,no_celltypes                        | CosMx                           | GSE277080                                                                                           | See MANIFEST.tsv                         | none stated                                                |          8 | 1556336 |    1556336 | all                                                             |          | Matched metadata by FOV and cell number. Selected sorted GEO sample IDs. No dissociated type reference in this series.                                                                                                                                                                                                                               |
| D7        | admitted_with_flags |                | no_celltypes,no_clone_labels                                 | BMKMANU S3000                   | GSE296896; GSE296897                                                                                |                                          | none stated                                                |         12 | 1530764 |    1530764 | all segmented cells                                             |        0 | Cellpose masks, 11.9 um per 35 px (GSM8979564). Only allele counts and serialized QS objects available for labels. BMKMANU S3000 kept as a distinct platform.                                                                                                                                                                                        |

## Decisions

### G0 · Which data can be used?

At least one admitted substrate for real tissue and one labelled dataset for FULL. Verdicts do not apply. Branch **FULL**. [Decision rows and intervals](../results/gates/G0.json).

{'substrates': ['D2', 'S1', 'D4', 'D5', 'S2', 'S3', 'S4', 'D7'], 'labelled': ['D2']}

### G1 · Do observed clones form compact patches?

At least 25 members. Median ≥0.5 in two datasets, or <0.2 in all imaging datasets. Verdicts {'H1': 'refuted'}. Branch **transplant**. [Decision rows and intervals](../results/gates/G1.json).

| dataset   |   clones |   sections |   median |      lo |     hi | borderline   | imaging   |
|:----------|---------:|-----------:|---------:|--------:|-------:|:-------------|:----------|
| D2        |      131 |          8 |  0.07996 | 0.05392 | 0.1262 | False        | True      |

### G2 · Do naive tests reject too often, and why?

Released, primary shape, size ≥100. T2 then T1. ≥15% in two platforms or ≤7.5% throughout at least two. Two directional contrasts with intervals excluding zero. Verdicts {'H2': 'supported', 'H3': 'inconclusive'}. Branch **full**. [Decision rows and intervals](../results/gates/G2.json).

| platform         | state    | gene_class   | methods      |   rate |      lo |     hi |   sections |   tests |   rejections | unit    | borderline   |
|:-----------------|:---------|:-------------|:-------------|-------:|--------:|-------:|-----------:|--------:|-------------:|:--------|:-------------|
| MERFISH/MERSCOPE | released | score        | ['T1']       | 0.1844 | 0.1214  | 0.3017 |          3 |   10800 |         1991 | section | True         |
| Slide-tags       | released | score        | ['T1']       | 0.5201 | 0.4953  | 0.5445 |          2 |    1046 |          544 | clone   | False        |
| Xenium           | nuclear  | score        | ['T1', 'T2'] | 0.2285 | 0.05089 | 0.3019 |          3 |    4320 |          987 | section | True         |
| Xenium           | released | score        | ['T1', 'T2'] | 0.3005 | 0.05357 | 0.3962 |          3 |    4320 |         1298 | section | True         |

| contrast                |   n_sections |   difference |      lo |       hi | predicted   | borderline   |
|:------------------------|-------------:|-------------:|--------:|---------:|:------------|:-------------|
| foreign minus intrinsic |            8 |     -0.1312  | -0.1613 | -0.08889 | False       | False        |
| released minus nuclear  |            4 |      0.06616 |  0.0256 |  0.1003  | True        | False        |

![Primary endpoints](../results/E3/figures/primary_endpoints.png)

Filled points show the larger rate used for the primary decision. Circles resample sections. Diamonds resample placements, conditional on the observed sections. [Endpoint table](../results/E3/tables/primary_endpoints.tsv).

Correction sufficiency was False. Checks are limited to available measurement states.

### G3 · Does relocation calibrate under misspecification?

3–7% throughout for calibration, 2–10% for approximation. Rank on 20% power at size 100. Verdicts {'H4': 'refuted'}. Branch **N4 exploratory**. [Decision rows and intervals](../results/gates/G3.json).

{'N2': 'incomplete', 'N4': 'incomplete', 'N3': 'incomplete', 'N1': 'incomplete', 'N0': 'incomplete', 'N5': 'not_run'}

### G4 · Do calls change, and does the null retain real effects?

≥5 original calls and successful fidelity. ≥25% lost in any study or <10% throughout. Power or retention below half flags conservatism. Verdicts {'H5': 'not_evaluable'}. Branch **skip**. [Decision rows and intervals](../results/gates/G4.json).

{'changes': [], 'power': {}, 'retention': []}

## Experiment results

### E0 · Conservative reference wall plus measured port CPU. See checks.tsv.

First rows of the [full table](../results/E0/tables/checks.tsv).

| step      | arch     | metric                                        |   max_error_pp |   tolerance_pp | pass   |
|:----------|:---------|:----------------------------------------------|---------------:|---------------:|:-------|
| reference | blobs    | naive_FPR_pct_by_gene_x_rho_n100              |              0 |            0   | True   |
| reference | blobs    | naive_FPR_pct_by_gene_x_size_rho10            |              0 |            0   | True   |
| reference | blobs    | geometry_FPR_pct_by_gene_x_rho_n100           |              0 |            0   | True   |
| reference | blobs    | scattered_control_naive_FPR_pct_by_gene_x_rho |              0 |            0   | True   |
| reference | blobs    | power_pct_geometry_G5_10x                     |              0 |            0   | True   |
| reference | blobs    | power_pct_naive_G5_10x                        |              0 |            0   | True   |
| reference | regional | naive_FPR_pct_by_gene_x_rho_n100              |              0 |            0   | True   |
| reference | regional | naive_FPR_pct_by_gene_x_size_rho10            |              0 |            0   | True   |
| reference | regional | geometry_FPR_pct_by_gene_x_rho_n100           |              0 |            0   | True   |
| reference | regional | scattered_control_naive_FPR_pct_by_gene_x_rho |              0 |            0   | True   |
| reference | regional | power_pct_geometry_G5_10x                     |              0 |            0   | True   |
| reference | regional | power_pct_naive_G5_10x                        |              0 |            0   | True   |
| port      | blobs    | naive_FPR_pct_by_gene_x_rho_n100              |              0 |            1.5 | True   |
| port      | blobs    | naive_FPR_pct_by_gene_x_size_rho10            |              0 |            1.5 | True   |
| port      | blobs    | geometry_FPR_pct_by_gene_x_rho_n100           |              0 |            1.5 | True   |
| port      | blobs    | scattered_control_naive_FPR_pct_by_gene_x_rho |              0 |            1.5 | True   |

| arch     |   genes | kind   |   rho |   size |   effect | method            |   tissues |    rate |      lo |      hi |
|:---------|--------:|:-------|------:|-------:|---------:|:------------------|----------:|--------:|--------:|--------:|
| blobs    |       5 | 10x    |   0.1 |    100 |        0 | naive             |       300 | 0.111   | 0.106   | 0.1164  |
| blobs    |       5 | 10x    |   0.1 |    100 |        0 | first             |       300 | 0.1367  | 0.1     | 0.1767  |
| blobs    |       5 | 10x    |   0.1 |    100 |        0 | scattered         |       300 | 0.04968 | 0.04798 | 0.05137 |
| blobs    |       5 | 10x    |   0.1 |    100 |        0 | geometry          |       300 | 0.06    | 0.03333 | 0.08667 |
| blobs    |       5 | 10x    |   0.1 |    100 |        0 | scattered_first   |       300 | 0.05    | 0.02667 | 0.07333 |
| blobs    |       5 | 10x    |   0.1 |    100 |        0 | lower             |       300 | 0.09005 | 0.08598 | 0.09428 |
| blobs    |       5 | 10x    |   0.1 |    100 |        0 | paired_difference |       300 | 0.07667 | 0.04    | 0.1133  |
| regional |       5 | 10x    |   0.1 |    100 |        0 | naive             |       300 | 0.3715  | 0.3642  | 0.3787  |
| regional |       5 | 10x    |   0.1 |    100 |        0 | first             |       300 | 0.38    | 0.3267  | 0.4333  |
| regional |       5 | 10x    |   0.1 |    100 |        0 | scattered         |       300 | 0.0486  | 0.04682 | 0.05038 |
| regional |       5 | 10x    |   0.1 |    100 |        0 | geometry          |       300 | 0.04    | 0.02    | 0.06333 |
| regional |       5 | 10x    |   0.1 |    100 |        0 | scattered_first   |       300 | 0.06333 | 0.03667 | 0.09333 |
| regional |       5 | 10x    |   0.1 |    100 |        0 | lower             |       300 | 0.2931  | 0.2875  | 0.2988  |
| regional |       5 | 10x    |   0.1 |    100 |        0 | paired_difference |       300 | 0.34    | 0.2899  | 0.3933  |

![Figure 1](../results/E0/figures/Fig1.png)

### E1 · 166 primary clone records

First rows of the [full table](../results/E1/tables/clone_geometry.parquet).

| dataset   | platform         | sample_id   | section_id   | label     | clone_id    | graph    | confidence   |   threshold | primary   | duplicate   |   n_cells |   same_clone_frac |   hetero_frac |   n_components |   gyration_ratio |   join_count_z |   isolates |   local_density |
|:----------|:-----------------|:------------|:-------------|:----------|:------------|:---------|:-------------|------------:|:----------|:------------|----------:|------------------:|--------------:|---------------:|-----------------:|---------------:|-----------:|----------------:|
| D2        | MERFISH/MERSCOPE | M1          | M1-1         | clone_id  | M1_1        | released | all          |         — | True      | False       |     13257 |           0.4449  |        0.3511 |           1924 |            2.024 |          4.156 |         31 |        0.007393 |
| D2        | MERFISH/MERSCOPE | M1          | M1-1         | clade_25  | M1_1_node3  | released | all          |         — | True      | False       |      4324 |           0.1648  |        0.3487 |           2609 |            3.793 |          6.247 |         13 |        0.007066 |
| D2        | MERFISH/MERSCOPE | M1          | M1-1         | clade_100 | M1_1_node3  | released | all          |         — | False     | True        |      4324 |           0.1648  |        0.3487 |           2609 |            3.793 |          6.247 |         13 |        0.007066 |
| D2        | MERFISH/MERSCOPE | M1          | M1-1         | clade_400 | M1_1_node3  | released | all          |         — | False     | True        |      4324 |           0.1648  |        0.3487 |           2609 |            3.793 |          6.247 |         13 |        0.007066 |
| D2        | MERFISH/MERSCOPE | M1          | M1-1         | clone_id  | M1_1        | knn6     | all          |         — | False     | False       |     13257 |           0.4387  |        0.3566 |           1176 |            2.024 |          2.432 |          0 |        0.007393 |
| D2        | MERFISH/MERSCOPE | M1          | M1-1         | clade_25  | M1_1_node3  | knn6     | all          |         — | False     | False       |      4324 |           0.1623  |        0.3561 |           2306 |            3.793 |          7.578 |          0 |        0.007066 |
| D2        | MERFISH/MERSCOPE | M1          | M1-1         | clade_100 | M1_1_node3  | knn6     | all          |         — | False     | True        |      4324 |           0.1623  |        0.3561 |           2306 |            3.793 |          7.578 |          0 |        0.007066 |
| D2        | MERFISH/MERSCOPE | M1          | M1-1         | clade_400 | M1_1_node3  | knn6     | all          |         — | False     | True        |      4324 |           0.1623  |        0.3561 |           2306 |            3.793 |          7.578 |          0 |        0.007066 |
| D2        | MERFISH/MERSCOPE | M1          | M1-2         | clone_id  | M1_3        | released | all          |         — | True      | False       |      5168 |           0.5628  |        0.3134 |            400 |            1.678 |        220.6   |          6 |        0.007268 |
| D2        | MERFISH/MERSCOPE | M1          | M1-2         | clone_id  | M1_1        | released | all          |         — | True      | False       |     15095 |           0.4971  |        0.3494 |           1667 |            1.892 |        139.3   |         47 |        0.00729  |
| D2        | MERFISH/MERSCOPE | M1          | M1-2         | clone_id  | M1_2        | released | all          |         — | True      | False       |      9998 |           0.5527  |        0.3075 |           1025 |            1.571 |        182.1   |         51 |        0.006835 |
| D2        | MERFISH/MERSCOPE | M1          | M1-2         | clone_id  | M1_4        | released | all          |         — | True      | False       |      4126 |           0.5212  |        0.311  |            597 |            2.649 |        195.1   |         40 |        0.006555 |
| D2        | MERFISH/MERSCOPE | M1          | M1-2         | clade_25  | M1_3_node9  | released | all          |         — | True      | False       |      2025 |           0.238   |        0.3133 |            931 |            2.606 |         91.09  |          3 |        0.007011 |
| D2        | MERFISH/MERSCOPE | M1          | M1-2         | clade_25  | M1_3_node11 | released | all          |         — | True      | False       |       230 |           0.01806 |        0.3304 |            218 |            7.979 |          7.023 |          0 |        0.006991 |
| D2        | MERFISH/MERSCOPE | M1          | M1-2         | clade_25  | M1_1_node3  | released | all          |         — | True      | False       |      4164 |           0.157   |        0.3491 |           2620 |            3.655 |         41.3   |         15 |        0.00709  |
| D2        | MERFISH/MERSCOPE | M1          | M1-2         | clade_25  | M1_2_node20 | released | all          |         — | True      | False       |       182 |           0.1494  |        0.4285 |            138 |            6.856 |         46.04  |          5 |        0.004821 |

### E2 · 23 sections with evaluable foreign signals

First rows of the [full table](../results/E2/tables/spillover.tsv).

| dataset   | section_id   | platform         | segmentation   |   ratio | flags   |   eligible |   typed_nonzero |   foreign_genes |   foreign_share |      slope |   effective_rho |   rho_low |   rho_high |     seed |
|:----------|:-------------|:-----------------|:---------------|--------:|:--------|-----------:|----------------:|----------------:|----------------:|-----------:|----------------:|----------:|-----------:|---------:|
| D2        | M1-1         | MERFISH/MERSCOPE | released       |    0.01 |         |      19546 |           19501 |              67 |       0.02746   |  0.01154   |        0.009618 |  0.008761 |   0.01049  | 20261215 |
| D2        | M1-2         | MERFISH/MERSCOPE | released       |    0.01 |         |      46163 |           45961 |              67 |       0.02246   |  0.001917  |        0.005254 |  0.004606 |   0.005953 | 20261216 |
| D2        | M1-3         | MERFISH/MERSCOPE | released       |    0.01 |         |      41740 |           41668 |              67 |       0.02117   |  0.002575  |        0.006738 |  0.006165 |   0.007314 | 20261217 |
| D2        | M1-4         | MERFISH/MERSCOPE | released       |    0.01 |         |      18370 |           18313 |              67 |       0.02225   |  0.002996  |        0.005627 |  0.004948 |   0.006386 | 20261218 |
| D2        | M2-1         | MERFISH/MERSCOPE | released       |    0.01 |         |      27069 |           27042 |              67 |       0.03258   |  0.008141  |        0.004315 |  0.003603 |   0.005063 | 20261219 |
| D2        | M3-1         | MERFISH/MERSCOPE | released       |    0.01 |         |      15541 |           15539 |              77 |       0.0441    |  0.01631   |        0.01884  |  0.01592  |   0.02179  | 20261220 |
| D2        | M3-2         | MERFISH/MERSCOPE | released       |    0.01 |         |      15535 |           15530 |              77 |       0.04966   |  0.01537   |        0.02278  |  0.02026  |   0.02527  | 20261221 |
| D2        | M3-3         | MERFISH/MERSCOPE | released       |    0.01 |         |      18620 |           18620 |              77 |       0.05271   |  0.009288  |        0.01436  |  0.01219  |   0.01656  | 20261222 |
| D2        | M3-4         | MERFISH/MERSCOPE | released       |    0.01 |         |      15818 |           15817 |              77 |       0.05064   |  0.01183   |        0.03213  |  0.02274  |   0.04758  | 20261223 |
| S1        | GSM9509134   | Xenium           | released       |    0.01 |         |      20993 |           20917 |             118 |       0.0004101 |  0.0005624 |        0.02941  |  0.02478  |   0.03452  | 20261224 |
| S1        | GSM9509134   | Xenium           | nuclear        |    0.01 |         |      20993 |           20703 |             118 |       0.000479  |  0.000639  |        0.01263  |  0.008657 |   0.01703  | 20261225 |
| S1        | GSM9509135   | Xenium           | released       |    0.01 |         |       4955 |            4796 |             118 |       0.0004487 | -1.604e-05 |        0.01047  |  0.001696 |   0.02256  | 20261226 |
| S1        | GSM9509135   | Xenium           | nuclear        |    0.01 |         |       4955 |            4543 |             118 |       0.0006353 | -1.12e-05  |        0.01886  |  0.006544 |   0.03297  | 20261227 |
| S1        | GSM9509136   | Xenium           | released       |    0.01 |         |       4334 |            4264 |             118 |       0.0002824 |  0.0004317 |        0.06469  |  0.03668  |   0.09508  | 20261228 |
| S1        | GSM9509136   | Xenium           | nuclear        |    0.01 |         |       4334 |            3877 |             118 |       0.0003888 |  0.0001559 |        0.03741  |  0.01618  |   0.05983  | 20261229 |
| S1        | GSM9509137   | Xenium           | released       |    0.01 |         |       8893 |            8817 |             118 |       0.0004432 |  0.0001306 |        0.08983  |  0.07432  |   0.1061   | 20261230 |

![Figure 2](../results/E2/figures/Fig2.png)

### E3 · L2, 33 sections. See omissions and instrument diagnostics.

First rows of the [full table](../results/E3/tables/fpr.parquet).

| platform      | test   | gene_class   |   size | generator   | state    |   alpha |   sections |   clones |   positives |   tests |    rate |      lo |      hi | unit    |
|:--------------|:-------|:-------------|-------:|:------------|:---------|--------:|-----------:|---------:|------------:|--------:|--------:|--------:|--------:|:--------|
| BMKMANU S3000 | T1     | high         |     25 | fpp         | released |    0.05 |          3 |      600 |      514525 | 4500200 | 0.1143  | 0.1046  | 0.1206  | section |
| BMKMANU S3000 | T1     | high         |     25 | fpp         | released |    0.01 |          3 |      600 |      314920 | 4500200 | 0.06998 | 0.06221 | 0.07503 | section |
| BMKMANU S3000 | T1     | high         |     25 | scattered   | released |    0.05 |          3 |      600 |      194224 | 4500200 | 0.04316 | 0.04176 | 0.04389 | section |
| BMKMANU S3000 | T1     | high         |     25 | scattered   | released |    0.01 |          3 |      600 |       86148 | 4500200 | 0.01914 | 0.01866 | 0.01947 | section |
| BMKMANU S3000 | T1     | high         |     25 | transplant  | released |    0.05 |          3 |      600 |      530716 | 4500200 | 0.1179  | 0.1103  | 0.1297  | section |
| BMKMANU S3000 | T1     | high         |     25 | transplant  | released |    0.01 |          3 |      600 |      319450 | 4500200 | 0.07099 | 0.06464 | 0.08002 | section |
| BMKMANU S3000 | T1     | high         |    100 | fpp         | released |    0.05 |          3 |      600 |      993715 | 4500200 | 0.2208  | 0.2118  | 0.2256  | section |
| BMKMANU S3000 | T1     | high         |    100 | fpp         | released |    0.01 |          3 |      600 |      622133 | 4500200 | 0.1382  | 0.132   | 0.1424  | section |
| BMKMANU S3000 | T1     | high         |    100 | scattered   | released |    0.05 |          3 |      600 |      207517 | 4500200 | 0.04611 | 0.04543 | 0.04736 | section |
| BMKMANU S3000 | T1     | high         |    100 | scattered   | released |    0.01 |          3 |      600 |       76696 | 4500200 | 0.01704 | 0.01624 | 0.01796 | section |
| BMKMANU S3000 | T1     | high         |    100 | transplant  | released |    0.05 |          3 |      600 |      953474 | 4500200 | 0.2119  | 0.1847  | 0.2532  | section |
| BMKMANU S3000 | T1     | high         |    100 | transplant  | released |    0.01 |          3 |      600 |      646293 | 4500200 | 0.1436  | 0.1192  | 0.1825  | section |
| BMKMANU S3000 | T1     | high         |    400 | fpp         | released |    0.05 |          3 |      600 |     1583711 | 4500200 | 0.3519  | 0.3481  | 0.3564  | section |
| BMKMANU S3000 | T1     | high         |    400 | fpp         | released |    0.01 |          3 |      600 |     1143720 | 4500200 | 0.2541  | 0.2499  | 0.2599  | section |
| BMKMANU S3000 | T1     | high         |    400 | scattered   | released |    0.05 |          3 |      600 |      230879 | 4500200 | 0.0513  | 0.05006 | 0.05291 | section |
| BMKMANU S3000 | T1     | high         |    400 | scattered   | released |    0.01 |          3 |      600 |       75939 | 4500200 | 0.01687 | 0.01615 | 0.01732 | section |

Primary geometry by platform and size. Scheduled and represented count sections. Planned and placed count labels. [Coverage by section](../results/E3/tables/placement_coverage.tsv).

| platform         | generator   |   size |   planned |   placed |   scheduled |   represented |   fraction |
|:-----------------|:------------|-------:|----------:|---------:|------------:|--------------:|-----------:|
| BMKMANU S3000    | transplant  |     25 |       600 |      600 |           3 |             3 |     1      |
| BMKMANU S3000    | transplant  |    100 |       600 |      600 |           3 |             3 |     1      |
| BMKMANU S3000    | transplant  |    400 |       600 |      600 |           3 |             3 |     1      |
| CosMx            | transplant  |     25 |      1200 |     1200 |           6 |             6 |     1      |
| CosMx            | transplant  |    100 |      1200 |     1144 |           6 |             6 |     0.9533 |
| CosMx            | transplant  |    400 |      1200 |      800 |           6 |             4 |     0.6667 |
| MERFISH/MERSCOPE | transplant  |     25 |      1200 |     1200 |           6 |             6 |     1      |
| MERFISH/MERSCOPE | transplant  |    100 |      1200 |     1200 |           6 |             6 |     1      |
| MERFISH/MERSCOPE | transplant  |    400 |      1200 |     1199 |           6 |             6 |     0.9992 |
| Slide-tags       | transplant  |     25 |       600 |      599 |           3 |             3 |     0.9983 |
| Slide-tags       | transplant  |    100 |       600 |      229 |           3 |             2 |     0.3817 |
| Slide-tags       | transplant  |    400 |       600 |        0 |           3 |             0 |     0      |
| Xenium           | transplant  |     25 |      1800 |     1711 |           9 |             9 |     0.9506 |
| Xenium           | transplant  |    100 |      1800 |     1400 |           9 |             7 |     0.7778 |
| Xenium           | transplant  |    400 |      1800 |     1224 |           9 |             7 |     0.68   |
| bead array       | transplant  |     25 |      1200 |     1200 |           6 |             6 |     1      |
| bead array       | transplant  |    100 |      1200 |     1004 |           6 |             6 |     0.8367 |
| bead array       | transplant  |    400 |      1200 |      601 |           6 |             4 |     0.5008 |

[Adjusted discoveries and direction of marginal foreign calls](../results/E3/tables/discoveries.tsv).

| platform         |   sections |   masks |   median |    p90 |   any_call |   any_fraction |   lower |   significant |   share_lower |
|:-----------------|-----------:|--------:|---------:|-------:|-----------:|---------------:|--------:|--------------:|--------------:|
| BMKMANU S3000    |          3 |    1200 |     1411 | 5733   |       1200 |         1      |       0 |             0 |               |
| CosMx            |          6 |    1944 |       12 |  410.4 |       1014 |         0.5216 |       0 |             0 |               |
| MERFISH/MERSCOPE |          6 |    2399 |       17 |  107   |       2219 |         0.925  |    2669 |          7022 |        0.3801 |
| Slide-tags       |          2 |     229 |      532 | 1019   |        229 |         1      |       0 |           190 |        0      |
| Xenium           |          7 |    2624 |       91 |  197   |       2229 |         0.8495 |    2288 |          4146 |        0.5519 |
| bead array       |          6 |    1605 |      244 | 2549   |       1600 |         0.9969 |       0 |             0 |               |

[Matched section and size comparisons across generators](../results/E3/tables/matched_geometries.tsv).

[Exploratory paired contrasts, separate from G2](../results/E3/tables/paired_sensitivity.tsv).

| contrast                        |   sections |   masks | unit    |   first |   second |   difference |        lo |       hi |
|:--------------------------------|-----------:|--------:|:--------|--------:|---------:|-------------:|----------:|---------:|
| foreign minus outer thirds      |          8 |    2453 | section |  0.0856 |  0.2445  |     -0.1589  | -0.1935   | -0.111   |
| foreign minus upper third       |          8 |    2453 | section |  0.0856 |  0.4222  |     -0.3366  | -0.4171   | -0.2353  |
| foreign minus lower third       |          8 |    2453 | section |  0.0856 |  0.06672 |      0.01888 | -0.0044   |  0.04645 |
| released minus nuclear, foreign |          3 |    1024 | section |  0.1343 |  0.08138 |      0.05295 |  0.002717 |  0.08808 |
| released minus nuclear, score   |          3 |    1024 | section |  0.2758 |  0.2107  |      0.06506 |  0.002679 |  0.09813 |
| released minus nuclear, high    |          4 |    1424 | section |  0.4636 |  0.3879  |      0.07574 |  0.03909  |  0.1038  |
| released minus nuclear, low     |          4 |    1424 | section |  0.111  |  0.07475 |      0.03621 |  0.01018  |  0.07007 |

[Generators by gene class and platform](../results/E3/tables/by_geometry.tsv).

[Neighbour interactions per null label](../results/E3/tables/interaction_summary.tsv).

![Figure 3](../results/E3/figures/Fig3.png)

![Figure 4](../results/E3/figures/Fig4.png)

### E4 · 33 sections, none. 19800 E4-only step 2 masks requested. Method priority under budget pressure: False. See coverage.tsv and failures.tsv. N5 not run.

First rows of the [full table](../results/E4/tables/calibration.parquet).

| platform      | null   |   size | generator   | scenario   |   alpha |   positives |    tests |     rate |     ks |      low |     high |   sections |   clones | unit    |       seed |
|:--------------|:-------|-------:|:------------|:-----------|--------:|------------:|---------:|---------:|-------:|---------:|---------:|-----------:|---------:|:--------|-----------:|
| BMKMANU S3000 | N0     |     25 | fpp         | base       |    0.05 |      476771 | 13501800 | 0.03531  | 0.7361 | 0.03219  | 0.03782  |          3 |      600 | section |  198913637 |
| BMKMANU S3000 | N0     |     25 | fpp         | base       |    0.01 |      194943 | 13501800 | 0.01444  | 0.7361 | 0.01256  | 0.01608  |          3 |      600 | section |  198913637 |
| BMKMANU S3000 | N0     |     25 | scattered   | base       |    0.05 |      160095 | 13501800 | 0.01186  | 0.7409 | 0.0116   | 0.01221  |          3 |      600 | section |  456749503 |
| BMKMANU S3000 | N0     |     25 | scattered   | base       |    0.01 |       31482 | 13501800 | 0.002332 | 0.7409 | 0.002244 | 0.002435 |          3 |      600 | section |  456749503 |
| BMKMANU S3000 | N0     |     25 | transplant  | base       |    0.05 |      456111 | 13501800 | 0.03378  | 0.7208 | 0.03068  | 0.03777  |          3 |      600 | section |  164980729 |
| BMKMANU S3000 | N0     |     25 | transplant  | base       |    0.01 |      165172 | 13501800 | 0.01223  | 0.7208 | 0.01065  | 0.01378  |          3 |      600 | section |  164980729 |
| BMKMANU S3000 | N0     |    100 | fpp         | base       |    0.05 |     1123077 | 13501800 | 0.08318  | 0.5588 | 0.08133  | 0.08554  |          3 |      600 | section |  552573352 |
| BMKMANU S3000 | N0     |    100 | fpp         | base       |    0.01 |      578984 | 13501800 | 0.04288  | 0.5588 | 0.04146  | 0.04443  |          3 |      600 | section |  552573352 |
| BMKMANU S3000 | N0     |    100 | scattered   | base       |    0.05 |      218169 | 13501800 | 0.01616  | 0.5772 | 0.01594  | 0.01642  |          3 |      600 | section | 3150544449 |
| BMKMANU S3000 | N0     |    100 | scattered   | base       |    0.01 |       38663 | 13501800 | 0.002864 | 0.5772 | 0.002822 | 0.002947 |          3 |      600 | section | 3150544449 |
| BMKMANU S3000 | N0     |    100 | transplant  | base       |    0.05 |     1018239 | 13501800 | 0.07542  | 0.5483 | 0.06462  | 0.09326  |          3 |      600 | section | 3460998383 |
| BMKMANU S3000 | N0     |    100 | transplant  | base       |    0.01 |      490063 | 13501800 | 0.0363   | 0.5483 | 0.02971  | 0.04831  |          3 |      600 | section | 3460998383 |
| BMKMANU S3000 | N0     |    400 | fpp         | base       |    0.05 |     2121895 | 13501800 | 0.1572   | 0.3875 | 0.1537   | 0.1616   |          3 |      600 | section | 1549936845 |
| BMKMANU S3000 | N0     |    400 | fpp         | base       |    0.01 |     1265537 | 13501800 | 0.09373  | 0.3875 | 0.09106  | 0.096    |          3 |      600 | section | 1549936845 |
| BMKMANU S3000 | N0     |    400 | scattered   | base       |    0.05 |      295881 | 13501800 | 0.02191  | 0.4138 | 0.02134  | 0.0225   |          3 |      600 | section | 1797657152 |
| BMKMANU S3000 | N0     |    400 | scattered   | base       |    0.01 |       55246 | 13501800 | 0.004092 | 0.4138 | 0.004015 | 0.004183 |          3 |      600 | section | 1797657152 |

Coverage and calibration by platform. An absent estimate indicates that no eligible placements contributed.

| platform         | null   | scenario   |   expected |   evaluable | complete   |   alpha |    positives |       tests |      rate |       ks |       low |      high |   sections |       clones | unit    |        seed |
|:-----------------|:-------|:-----------|-----------:|------------:|:-----------|--------:|-------------:|------------:|----------:|---------:|----------:|----------:|-----------:|-------------:|:--------|------------:|
| BMKMANU S3000    | N2     | base       |       5400 |        3302 | False      |    0.05 |    1.541e+06 |   7.442e+07 |   0.02071 |   0.5854 |   0.01734 |   0.02278 |          3 | 3302         | section |   7.836e+07 |
| CosMx            | N2     | base       |      10344 |        5928 | False      |    0.05 |    2.327e+05 |   5.928e+06 |   0.03926 |   0.1646 |   0.03023 |   0.04932 |          6 | 5928         | section |   9.215e+08 |
| MERFISH/MERSCOPE | N2     | base       |      10799 |        6199 | False      |    0.05 |    3.165e+04 |   1.172e+06 |   0.027   |   0.3724 |   0.02149 |   0.03214 |          6 | 6199         | section |   2.855e+09 |
| Slide-tags       | N2     | base       |       4428 |        1122 | False      |    0.05 |    5.765e+05 |   2.351e+07 |   0.02453 |   0.4554 |   0.02102 |   0.02755 |          3 | 1122         | section |   1.893e+09 |
| Xenium           | N2     | base       |      14735 |        7224 | False      |    0.05 |    1.56e+05  |   4.883e+06 |   0.03194 |   0.3378 |   0.02446 |   0.05106 |          8 | 7224         | section |   2.771e+07 |
| bead array       | N2     | base       |       9205 |        5692 | False      |    0.05 |    1.43e+06  |   7.658e+07 |   0.01867 |   0.5752 |   0.0161  |   0.02147 |          6 | 5692         | section |   2.418e+09 |
| BMKMANU S3000    | N4     | base       |       5400 |           0 | False      |  —    |  —         | —         | —       | —      | —       | —       |        — |  —         | —     | —         |
| CosMx            | N4     | base       |      10344 |           0 | False      |  —    |  —         | —         | —       | —      | —       | —       |        — |  —         | —     | —         |
| MERFISH/MERSCOPE | N4     | base       |      10799 |        3737 | False      |    0.05 | 8706         |   4.634e+05 |   0.01879 |   0.3887 |   0.01587 |   0.02046 |          3 | 3737         | section |   1.292e+09 |
| Slide-tags       | N4     | base       |       4428 |        2000 | False      |    0.05 |    5.095e+05 |   4.191e+07 |   0.01216 |   0.5187 |   0.0111  |   0.01386 |          3 | 2000         | section |   7.966e+07 |
| Xenium           | N4     | base       |      14735 |        4638 | False      |    0.05 |    1.137e+05 |   7.863e+06 |   0.01446 |   0.4903 |   0.01193 |   0.02508 |          5 | 4638         | section |   9.531e+08 |
| bead array       | N4     | base       |       9205 |           0 | False      |  —    |  —         | —         | —       | —      | —       | —       |        — |  —         | —     | —         |
| BMKMANU S3000    | N3     | base       |       5400 |        5400 | True       |    0.05 |    3.232e+06 |   1.215e+08 |   0.0266  |   0.5559 |   0.02542 |   0.02852 |          3 | 5400         | section |   3.749e+09 |
| CosMx            | N3     | base       |      10344 |       10344 | True       |    0.05 |    5.062e+05 |   1.034e+07 |   0.04893 |   0.1598 |   0.03963 |   0.05774 |          6 |    1.034e+04 | section |   3.5e+08   |
| MERFISH/MERSCOPE | N3     | base       |      10799 |       10799 | True       |    0.05 |    7.79e+04  |   2.039e+06 |   0.0382  |   0.3359 |   0.02696 |   0.05266 |          6 |    1.08e+04  | section |   2.336e+09 |
| Slide-tags       | N3     | base       |       4428 |        4428 | True       |    0.05 |    2.18e+06  |   9.272e+07 |   0.02352 |   0.2873 |   0.02326 |   0.02367 |          3 | 4428         | section |   1.904e+09 |
| Xenium           | N3     | base       |      14735 |       14735 | True       |    0.05 |    6.824e+05 |   1.853e+07 |   0.03683 |   0.2576 |   0.03427 |   0.0435  |          9 |    1.474e+04 | section |   2.785e+09 |
| bead array       | N3     | base       |       9205 |        9205 | True       |    0.05 |    2.56e+06  |   1.161e+08 |   0.02205 |   0.5373 |   0.01684 |   0.03546 |          6 | 9205         | section |   2.995e+09 |
| BMKMANU S3000    | N1     | base       |       5400 |        5400 | True       |    0.05 |    1.62e+06  |   1.215e+08 |   0.01333 |   0.5745 |   0.01205 |   0.01537 |          3 | 5400         | section |   2.116e+09 |
| CosMx            | N1     | base       |      10344 |       10344 | True       |    0.05 |    1.85e+05  |   1.034e+07 |   0.01789 |   0.1957 |   0.01636 |   0.01942 |          6 |    1.034e+04 | section |   2.112e+09 |
| MERFISH/MERSCOPE | N1     | base       |      10799 |       10799 | True       |    0.05 |    3.191e+04 |   2.039e+06 |   0.01565 |   0.3393 |   0.01369 |   0.01742 |          6 |    1.08e+04  | section |   1.913e+09 |
| Slide-tags       | N1     | base       |       4428 |        4428 | True       |    0.05 |    2.278e+06 |   9.272e+07 |   0.02457 |   0.2959 |   0.01871 |   0.03245 |          3 | 4428         | section |   2.459e+09 |
| Xenium           | N1     | base       |      14735 |       14335 | False      |    0.05 |    8.043e+05 |   1.691e+07 |   0.04756 |   0.2941 |   0.02293 |   0.08079 |          9 |    1.434e+04 | section |   3.337e+09 |
| bead array       | N1     | base       |       9205 |        8204 | False      |    0.05 |    3.53e+06  |   1.082e+08 |   0.03263 |   0.5662 |   0.01336 |   0.08706 |          6 | 8204         | section |   1.378e+08 |
| BMKMANU S3000    | N0     | base       |       5400 |        5400 | True       |    0.05 |    7.892e+06 |   1.215e+08 |   0.06495 |   0.5628 |   0.06034 |   0.0725  |          3 | 5400         | section |   3.522e+09 |
| CosMx            | N0     | base       |      10344 |       10344 | True       |    0.05 |    1.567e+06 |   1.034e+07 |   0.1515  |   0.1501 |   0.1149  |   0.1931  |          6 |    1.034e+04 | section |   3.402e+09 |
| MERFISH/MERSCOPE | N0     | base       |      10799 |       10799 | True       |    0.05 |    2.911e+05 |   2.039e+06 |   0.1428  |   0.3053 |   0.08848 |   0.205   |          6 |    1.08e+04  | section |   7.699e+08 |
| Slide-tags       | N0     | base       |       4428 |        4428 | True       |    0.05 |    7.613e+06 |   9.272e+07 |   0.08211 |   0.28   |   0.07231 |   0.08939 |          3 | 4428         | section |   1.605e+09 |
| Xenium           | N0     | base       |      14735 |       14735 | True       |    0.05 |    1.572e+06 |   1.853e+07 |   0.08481 |   0.2654 |   0.05464 |   0.1704  |          9 |    1.474e+04 | section |   3.248e+09 |
| bead array       | N0     | base       |       9205 |        9205 | True       |    0.05 |    5.373e+06 |   1.161e+08 |   0.04628 |   0.5232 |   0.02822 |   0.07152 |          6 | 9205         | section |   3.574e+09 |

[Sensitivity to Monte Carlo resolution](../results/E4/tables/draw_sensitivity.tsv) uses the primary platform strata and all filtered individual genes. Rates use only matched reference distributions. [Failures by reason](../results/E4/tables/draw_sensitivity_failures.tsv).

| platform         | null   |   targets |   matched |   tests |   rate_199 |   rate_399 |   difference |        low |       high |   mismatch |
|:-----------------|:-------|----------:|----------:|--------:|-----------:|-----------:|-------------:|-----------:|-----------:|-----------:|
| MERFISH/MERSCOPE | N0     |      1200 |      1200 |  148800 |    0.143   |    0.1445  |    0.001512  |  0.0002218 |  0.003528  |          0 |
| MERFISH/MERSCOPE | N1     |      1200 |      1200 |  148800 |    0.0172  |    0.01655 |   -0.0006519 | -0.00131   | -4.032e-05 |          0 |
| MERFISH/MERSCOPE | N2     |      1200 |      1200 |  148800 |    0.03185 |    0.03177 |   -8.737e-05 | -0.0004234 |  0.000121  |          0 |
| MERFISH/MERSCOPE | N3     |      1200 |      1200 |  148800 |    0.01984 |    0.01916 |   -0.0006788 | -0.000746  | -0.0005847 |          0 |
| MERFISH/MERSCOPE | N4     |      1200 |       854 |  105896 |    0.02956 |    0.02911 |   -0.0004438 | -0.0007044 | -3.346e-05 |          0 |
| Slide-tags       | N0     |       229 |       229 | 4792447 |    0.1435  |    0.1449  |    0.00136   |  0.001245  |  0.00147   |          0 |
| Slide-tags       | N1     |       229 |       229 | 4792447 |    0.01777 |    0.01769 |   -8.534e-05 | -0.0001984 |  2.15e-05  |          0 |
| Slide-tags       | N2     |       229 |         0 |       0 |            |            |              |            |            |          0 |
| Slide-tags       | N3     |       229 |       229 | 4792447 |    0.02698 |    0.02704 |    6.719e-05 | -0.0002735 |  0.000417  |          0 |
| Slide-tags       | N4     |       229 |       150 | 3142550 |    0.01769 |    0.01765 |   -3.819e-05 | -0.0001777 |  0.0001069 |          0 |
| Xenium           | N0     |      1024 |      1024 | 1178480 |    0.09827 |    0.0987  |    0.0004302 |  9.478e-05 |  0.002059  |          0 |
| Xenium           | N1     |      1024 |      1024 | 1178480 |    0.02688 |    0.02667 |   -0.0002155 | -0.0007827 | -0.0001174 |          0 |
| Xenium           | N2     |      1024 |       589 |  184168 |    0.03352 |    0.03301 |   -0.0005158 | -0.001216  |  0.0001196 |          0 |
| Xenium           | N3     |      1024 |      1024 | 1178480 |    0.02303 |    0.02282 |   -0.0002096 | -0.0004153 | -0.0001763 |          0 |
| Xenium           | N4     |      1024 |       843 |  616016 |    0.03038 |    0.03032 |   -6.006e-05 | -0.0001783 |  0.0002485 |          0 |

[Secondary summed-marker analysis](../results/E4/tables/score_sensitivity.tsv) on placements with successful reference draws at both resolutions. [Marker panels](../results/E4/tables/score_sensitivity_panels.tsv).

![Summed scores and coverage](../results/E4/figures/score_rates.png)

![Figure 5](../results/E4/figures/Fig5.png)

### E5 · PEtracer M3-T1, test and paired local sensitivity

First rows of the [full table](../results/E5/tables/fidelity.tsv).

| study   | fidelity   | confidence   |   lineage_cells |   spatial_cells |   n_families |   matched_pairs |   sections |   draws |   spatial_seed |   threshold | target                                                          | source                                                                                                            | source_p                                                                    | protocol_null   | study_null   | orthogonal_validation   |
|:--------|:-----------|:-------------|----------------:|----------------:|-------------:|----------------:|-----------:|--------:|---------------:|------------:|:----------------------------------------------------------------|:------------------------------------------------------------------------------------------------------------------|:----------------------------------------------------------------------------|:----------------|:-------------|:------------------------|
| D2      | failed     | released     |            5433 |           46862 |         1374 |            2638 |          3 |    1000 |       20261215 |        0.05 | Cldn4 higher lineage I and lower spatial I than Fgf1 and Fgfbp1 | https://github.com/jweissmanlab/PEtracer-2025/blob/3a8076a2ac4d6a99f305c4ae1caa984b77188549/tumor_tracing/plot.py | analytic normal-tail; protocol uses upper-tail empirical p, BH across genes | none            | N4           | not assessed            |

[All reproduced statistics and local sensitivity results](../results/E5/tables/calls.parquet).

[Population check](../results/E5/tables/source_sensitivity.tsv) motivated by the [source code audit](../results/E5/tables/source_audit.tsv). This is separate from the fidelity gate.

| gene   |   lineage_i |   protocol_spatial_i |   source_spatial_i |
|:-------|------------:|---------------------:|-------------------:|
| Cldn4  |      0.3924 |              0.1685  |            0.1311  |
| Fgf1   |      0.198  |              0.09064 |            0.0636  |
| Fgfbp1 |      0.1259 |              0.06602 |            0.03355 |

![Figure 6](../results/E5/figures/Fig6.png)

### E6 · No qualifying real positive control

First rows of the [full table](../results/E6/tables/retention.tsv).

| study   | retention   | reason                            |
|:--------|:------------|:----------------------------------|
| D5      |             | No independent two-line reference |
| D6      |             | Below admission threshold         |

### E7 · Gate conditions unmet

No table. See the execution record.

Figure 7 omitted. No corresponding figure available for this run.

## Hypotheses

| question   | verdict       | evidence   | borderline   |
|:-----------|:--------------|:-----------|:-------------|
| H1         | refuted       | G1         | False        |
| H2         | supported     | G2         | True         |
| H3         | inconclusive  | G2         | False        |
| H4         | refuted       | G3         | False        |
| H5         | not_evaluable | G4         | False        |

# Deviations and unavailable analyses



## Execution record

- Acquisition began after the lattice check. Listing probes, literature verification and software preparation ran alongside setup. Transfers were queued in priority order with independent public sources fetched concurrently. Data admission used processed files only. No account or author contact was used. The network retried transient failures. Some concurrent exploratory metadata and setup calls lack individual CPU measurements. Wall time includes waits. The initial reference run is charged at elapsed time. The port ran concurrently and its CPU time is recorded separately.
- The reported Python environment includes installed dependencies for available analyses. A package-name collision was corrected before the admission run by replacing the unrelated pycea package with pycea-lineage. The reference and port were run on the same core libraries. Extra optional packages were resolved after the lattice calculation started.
- R and Rscript were unavailable. RCTD, C-SIDE, cellAdmix, smiDE and [SPLIT](https://www.nature.com/articles/s41592-026-03089-8) could not be run. The GPU had less than the specified memory for resolVI. The tool screen found [MisTIC](https://pmc.ncbi.nlm.nih.gov/articles/PMC12724677/), but its scripts and ProSeg are outside the approved installation list. Squidpy lacked a wheel-only dependency solution. The interaction analysis uses LIANA where feasible. Transcript-level arms are limited to datasets with usable molecules. No variogram surrogate was implemented.
- Sampling a single clone requires a definition of the background. The range test uses the observed clone and complement. The autocorrelation graph links pairs within the clone. The synthetic pseudobulk comparison draws disjoint, equally sized controls. These implementations do not reproduce the multiclone analyses in the cited studies. The calibration screen uses marginal p-values. Dropped tests are not rerandomized to obtain a pass. A nominally valid test can also miss the screen due to sampling variability, discrete counts or ties.
- Tissue labels, expression and locations are held fixed when sampling masks. Only the upper and lower intrinsic strata are interpreted separately. The complete intrinsic pool enters the mechanism contrast. The local covariance model uses a quadratic trend and adjacent other-type counts. The additional same-type covariate and overlap-ratio correction are absent. Sparse matrix implementations were checked against dense results. Simulated and observed masks are evaluated subject to the geometric feasibility and matching constraints. Failed placements are reported without assigning p-values.
- The projection uses a timed first section, panel-size ratios and a sampled interaction call per condition. Runtime can vary sharply across sections. The Monte Carlo reference bank is shared within a condition. Bootstrap intervals do not account for reference bank variability, selection of the larger class or donor nesting.
- The protocol and configuration were not externally registered. The literature screen detected related prior work. This is an independent benchmark. No priority claim is warranted.

## Resolution and scope

- Monte Carlo p-values are discrete. With 199 draws the two-sided floor for T2 is 0.01. At a Benjamini–Hochberg target of 5%, at least one fifth of the tested genes must have p-values below their common qualifying cutoff for even one call. The plus-one T3 empirical floor is 1/12001. With 121 or more genes Bonferroni adjustment makes the strict 0.01 cutoff unattainable. The discovery counts therefore do not measure error control on their own.
- S1 used the Dong et al. [lung reference](https://cellxgene.cziscience.com/collections/bd552f76-1f1b-43a3-b9ee-0aace57e90d6), attributed under CC BY 4.0, with cell-type assignments collapsed to broad classes. Matching is by tissue and study, not individual. Nucleus-only measurements restrict transcripts to assigned matrix cells, overlapping the nucleus with quality value at least 20. The paired comparison changes depth and nuclear enrichment as well as boundary exposure. Its sign alone cannot identify transfer.
- BMKMANU S3000 is reported in a separate stratum outside the named platform list. Where a processed section has neither labels nor typed cells, the analysis of intrinsic genes treats all cells as eligible. This is a separate, more heterogeneous target population. The instrument screen uses at most the five sections per dataset and platform scheduled at the top level, requiring 1,000 eligible cells per analysed section.
- A section’s successful mask count may be smaller than its target. Inference for transferred shapes conditions on feasibility. The configuration and tested code fix a finite number of placement attempts per template. Clades repeated across tree depths are retained as duplicate records but counted only once for the primary geometry summary. Distinct nested clades still share cells.


## Additional robustness checks

- The measurement comparison in the mechanism gate pools genes and derived scores per mask. Those endpoints are correlated. The gene-class comparison includes the middle third of the intrinsic ranking. The supplementary table also compares foreign markers with just the outer thirds and splits the measurement contrast by class. These descriptive checks were added during computation. They do not determine the verdict. The primary cross-platform endpoint takes the larger eligible rate. Its intervals condition on the chosen endpoint.
- Across several data sources each platform has its own section limit. This retains the separate Slide-tags and bead-array strata of D4 and the distinct imaging platforms in S3. At the second scale level, paired nuclear counts were evaluated wherever available as an extra measurement check. The interaction arm stops on a section after three failed evaluations. An unavailable interaction test does not imply absence of communication.
- The calibration comparison uses all genes meeting the expression filter. The original size and generator grid feeds the base comparison and the power calculation. Where the chosen scale omits a required misspecification, the calibration step draws additional masks for that perturbation only. Method-specific coverage and per-mask failures accompany the estimates. Power is conditional on successful placements and two methods can therefore have different denominators. A field shift moves a single binary label. When the only eligible type cannot be removed, the alternative eligibility check can add a non-eligible type alone. Unlabelled sections do not support this check.
- Complete coverage is required for selection. The protocol maps no selected null to a negative remedy verdict, including when a required scenario is unavailable. This is a failure to meet the benchmark standard. It cannot establish that all alternatives are miscalibrated. Section intervals with few sections use whole simulated labels as the resampling unit and condition on the reference draws.


## Extended data and source checks

- The matched geometry analysis compares the selected marker endpoint at shared sizes within each section. Its equal section weights differ from the primary pooled comparison. The B sensitivity doubles the number of ranks including the observed value, from 200 to 400. It holds the primary section, size and generator strata fixed, verifies the original rank histograms and retains matched placements. The supplementary summed-score check reuses these draws. This additional check addresses the difference between summed-marker results and the panel of individual genes used for method selection. Neither check changes a gate. The source and extended stages are separately timed after G4.
- In the PEtracer reconstruction the prespecified spatial graph included malignant cells only. The source restricts by tumour ID and uses a pooled coordinate graph. A post hoc reconstruction checks this broader population, verifying the deposited counts, section order and coordinates. Its ranking is reported separately. The exact original software and published numerical outputs have not been verified. The published code was read as text only.
- An unrestricted re-analysis result and one based on spatially restricted swaps differ in their null hypotheses. Failed reproduction, incomplete calibration, a small number of biological specimens and lack of an independent positive control preclude conclusions about the fraction of previously published calls affected.



## Scattered-label exclusions

| dataset   | section_id   | platform         | test   |    rate | passed   |       seed | diagnostic                                     |   mc_floor |   genes |   clones |   tests |   ties_at_one |
|:----------|:-------------|:-----------------|:-------|--------:|:---------|-----------:|:-----------------------------------------------|-----------:|--------:|---------:|--------:|--------------:|
| D2        | M1-1         | MERFISH/MERSCOPE | T2     | 0.02774 | False    |  349994170 | outside band; check ties and null discreteness |  0.01      |     124 |      200 |   24800 |       0.1634  |
| D2        | M1-2         | MERFISH/MERSCOPE | T2     | 0.02375 | False    | 3362993401 | outside band; check ties and null discreteness |  0.01      |     124 |      200 |   24800 |       0.1961  |
| D2        | M1-3         | MERFISH/MERSCOPE | T2     | 0.0281  | False    | 3979523486 | outside band; check ties and null discreteness |  0.01      |     124 |      200 |   24800 |       0.1598  |
| S1        | GSM9509134   | Xenium           | T2     | 0.02444 | False    | 2421455852 | outside band; check ties and null discreteness |  0.01      |    4145 |      200 |  829000 |       0.3258  |
| S1        | GSM9509136   | Xenium           | T2     | 0.02866 | False    | 3196645510 | outside band; check ties and null discreteness |  0.01      |    3532 |      200 |  706400 |       0.1959  |
| S1        | GSM9509137   | Xenium           | T2     | 0.02974 | False    | 3761238665 | outside band; check ties and null discreteness |  0.01      |    4534 |      200 |  906800 |       0.2313  |
| S1        | GSM9509139   | Xenium           | T2     | 0.02678 | False    | 3574042082 | outside band; check ties and null discreteness |  0.01      |    3781 |      200 |  756200 |       0.2437  |
| D4        | B94_04       | bead array       | T2     | 0.01839 | False    | 2399884595 | outside band; check ties and null discreteness |  0.01      |   10662 |      200 | 2132400 |       0.3475  |
| D4        | B94_20       | bead array       | T2     | 0.02599 | False    | 1858738371 | outside band; check ties and null discreteness |  0.01      |    6172 |      200 | 1234400 |       0.1676  |
| D4        | B99_22       | bead array       | T2     | 0.0208  | False    | 1387876050 | outside band; check ties and null discreteness |  0.01      |    7537 |      200 | 1507400 |       0.2463  |
| D4        | C12_01       | bead array       | T2     | 0.02531 | False    |  927009089 | outside band; check ties and null discreteness |  0.01      |    4161 |      200 |  832200 |       0.1854  |
| D4        | C12_02       | bead array       | T2     | 0.02022 | False    | 1861837589 | outside band; check ties and null discreteness |  0.01      |    9918 |      200 | 1983600 |       0.3084  |
| D4        | L1_Puck1     | Slide-tags       | T2     | 0.02611 | False    | 1617542201 | outside band; check ties and null discreteness |  0.01      |   21255 |      200 | 4251000 |       0.2698  |
| D4        | L2_Puck1     | Slide-tags       | T2     | 0.02836 | False    |  296201541 | outside band; check ties and null discreteness |  0.01      |   20798 |      200 | 4159600 |       0.2326  |
| D4        | L3_Puck1     | Slide-tags       | T2     | 0.02859 | False    | 3338922265 | outside band; check ties and null discreteness |  0.01      |   20765 |      200 | 4153000 |       0.2284  |
| D4        | L3_Puck2     | Slide-tags       | T2     | 0.02876 | False    | 2865188490 | outside band; check ties and null discreteness |  0.01      |   16953 |      200 | 3390600 |       0.1805  |
| D4        | L4_Puck1     | Slide-tags       | T2     | 0.02616 | False    | 2413379617 | outside band; check ties and null discreteness |  0.01      |   19451 |      200 | 3890200 |       0.2456  |
| D5        | GSM9269159   | bead array       | T2     | 0.01359 | False    | 2664673784 | outside band; check ties and null discreteness |  0.01      |   24708 |      200 | 4941600 |       0.6065  |
| D5        | GSM9269159   | bead array       | T3     | 0.02525 | False    | 2664673784 | outside band; check ties and null discreteness |  8.333e-05 |   24708 |      200 | 4941600 |       0.562   |
| D5        | GSM9269159   | bead array       | T4     | 0.02253 | False    | 2664673784 | outside band; check ties and null discreteness |  0.005     |   24708 |      200 | 4941600 |       0.01987 |
| D5        | GSM9269159   | bead array       | T5     | 0.02554 | False    | 2664673784 | outside band; check ties and null discreteness |  0         |   24708 |      200 | 4941600 |       0.2595  |
| D5        | GSM9269160   | bead array       | T2     | 0.01718 | False    | 1935995624 | outside band; check ties and null discreteness |  0.01      |   13933 |      200 | 2786600 |       0.5306  |
| D5        | GSM9269160   | bead array       | T4     | 0.02723 | False    | 1935995624 | outside band; check ties and null discreteness |  0.005     |   13933 |      200 | 2786600 |       0.01485 |
| D5        | GSM9269161   | bead array       | T2     | 0.01447 | False    | 4206830387 | outside band; check ties and null discreteness |  0.01      |    8398 |      200 | 1679600 |       0.7394  |
| D5        | GSM9269161   | bead array       | T3     | 0.02525 | False    | 4206830387 | outside band; check ties and null discreteness |  8.333e-05 |    8398 |      200 | 1679600 |       0.6979  |
| D5        | GSM9269161   | bead array       | T4     | 0.01796 | False    | 4206830387 | outside band; check ties and null discreteness |  0.005     |    8398 |      200 | 1679600 |       0.01788 |
| D5        | GSM9269161   | bead array       | T5     | 0.02016 | False    | 4206830387 | outside band; check ties and null discreteness |  0         |    8398 |      200 | 1679600 |       0.3679  |
| D5        | GSM9269162   | bead array       | T2     | 0.01254 | False    | 3622316700 | outside band; check ties and null discreteness |  0.01      |   10098 |      200 | 2019600 |       0.7141  |
| D5        | GSM9269162   | bead array       | T3     | 0.02383 | False    | 3622316700 | outside band; check ties and null discreteness |  8.333e-05 |   10098 |      200 | 2019600 |       0.6791  |
| D5        | GSM9269162   | bead array       | T4     | 0.01828 | False    | 3622316700 | outside band; check ties and null discreteness |  0.005     |   10098 |      200 | 2019600 |       0.02286 |
| D5        | GSM9269162   | bead array       | T5     | 0.01944 | False    | 3622316700 | outside band; check ties and null discreteness |  0         |   10098 |      200 | 2019600 |       0.3568  |
| D5        | GSM9269163   | bead array       | T2     | 0.01287 | False    | 2587358699 | outside band; check ties and null discreteness |  0.01      |    8649 |      200 | 1729800 |       0.6852  |
| D5        | GSM9269163   | bead array       | T3     | 0.02522 | False    | 2587358699 | outside band; check ties and null discreteness |  8.333e-05 |    8649 |      200 | 1729800 |       0.6444  |
| D5        | GSM9269163   | bead array       | T4     | 0.02205 | False    | 2587358699 | outside band; check ties and null discreteness |  0.005     |    8649 |      200 | 1729800 |       0.02797 |
| D5        | GSM9269163   | bead array       | T5     | 0.0215  | False    | 2587358699 | outside band; check ties and null discreteness |  0         |    8649 |      200 | 1729800 |       0.2731  |
| S2        | GSM7780154   | Xenium           | T2     | 0.02926 | False    | 3425248689 | outside band; check ties and null discreteness |  0.01      |     312 |      200 |   62400 |       0.1985  |
| S3        | GSM9238728   | CosMx            | T2     | 0.02711 | False    | 3830275503 | outside band; check ties and null discreteness |  0.01      |    1000 |      200 |  200000 |       0.1898  |
| S3        | GSM9238729   | CosMx            | T2     | 0.01935 | False    | 4073843864 | outside band; check ties and null discreteness |  0.01      |    1000 |      200 |  200000 |       0.2471  |
| S3        | GSM9238730   | MERFISH/MERSCOPE | T2     | 0.02243 | False    | 2845423156 | outside band; check ties and null discreteness |  0.01      |     255 |      200 |   51000 |       0.3555  |
| S3        | GSM9238731   | MERFISH/MERSCOPE | T2     | 0.01211 | False    | 1036080892 | outside band; check ties and null discreteness |  0.01      |     251 |      200 |   50200 |       0.5954  |
| S3        | GSM9238731   | MERFISH/MERSCOPE | T3     | 0.024   | False    | 1036080892 | outside band; check ties and null discreteness |  8.333e-05 |     251 |      200 |   50200 |       0.5686  |
| S3        | GSM9238731   | MERFISH/MERSCOPE | T4     | 0.02141 | False    | 1036080892 | outside band; check ties and null discreteness |  0.005     |     251 |      200 |   50200 |       0.06769 |
| S3        | GSM9238731   | MERFISH/MERSCOPE | T5     | 0.02209 | False    | 1036080892 | outside band; check ties and null discreteness |  0         |     251 |      200 |   50200 |       0.2712  |
| S3        | GSM9238733   | MERFISH/MERSCOPE | T2     | 0.02145 | False    |  155410284 | outside band; check ties and null discreteness |  0.01      |     220 |      200 |   44000 |       0.3365  |
| S3        | GSM9238734   | MERFISH/MERSCOPE | T2     | 0.01314 | False    | 4247198861 | outside band; check ties and null discreteness |  0.01      |     255 |      200 |   51000 |       0.5694  |
| S3        | GSM9238734   | MERFISH/MERSCOPE | T3     | 0.02451 | False    | 4247198861 | outside band; check ties and null discreteness |  8.333e-05 |     255 |      200 |   51000 |       0.5315  |
| S3        | GSM9238734   | MERFISH/MERSCOPE | T4     | 0.02284 | False    | 4247198861 | outside band; check ties and null discreteness |  0.005     |     255 |      200 |   51000 |       0.06957 |
| S3        | GSM9238734   | MERFISH/MERSCOPE | T5     | 0.02494 | False    | 4247198861 | outside band; check ties and null discreteness |  0         |     255 |      200 |   51000 |       0.2287  |
| S4        | GSM8513810   | CosMx            | T2     | 0.02706 | False    | 3623298392 | outside band; check ties and null discreteness |  0.01      |    1000 |      200 |  200000 |       0.1726  |
| D7        | GSM8979564   | BMKMANU S3000    | T2     | 0.01725 | False    |  925779364 | outside band; check ties and null discreteness |  0.01      |   22688 |      200 | 4537600 |       0.5824  |
| D7        | GSM8979564   | BMKMANU S3000    | T3     | 0.02752 | False    |  925779364 | outside band; check ties and null discreteness |  8.333e-05 |   22688 |      200 | 4537600 |       0.5624  |
| D7        | GSM8979564   | BMKMANU S3000    | T4     | 0.02208 | False    |  925779364 | outside band; check ties and null discreteness |  0.005     |   22688 |      200 | 4537600 |       0.03137 |
| D7        | GSM8979564   | BMKMANU S3000    | T5     | 0.02458 | False    |  925779364 | outside band; check ties and null discreteness |  0         |   22688 |      200 | 4537600 |       0.3535  |
| D7        | GSM8979565   | BMKMANU S3000    | T2     | 0.01668 | False    | 1895122926 | outside band; check ties and null discreteness |  0.01      |   23240 |      200 | 4648000 |       0.5806  |
| D7        | GSM8979565   | BMKMANU S3000    | T3     | 0.02783 | False    | 1895122926 | outside band; check ties and null discreteness |  8.333e-05 |   23240 |      200 | 4648000 |       0.5596  |
| D7        | GSM8979565   | BMKMANU S3000    | T4     | 0.02146 | False    | 1895122926 | outside band; check ties and null discreteness |  0.005     |   23240 |      200 | 4648000 |       0.03232 |
| D7        | GSM8979565   | BMKMANU S3000    | T5     | 0.0246  | False    | 1895122926 | outside band; check ties and null discreteness |  0         |   23240 |      200 | 4648000 |       0.3525  |
| D7        | GSM8979566   | BMKMANU S3000    | T2     | 0.01616 | False    |  670061504 | outside band; check ties and null discreteness |  0.01      |   21581 |      200 | 4316200 |       0.5692  |
| D7        | GSM8979566   | BMKMANU S3000    | T3     | 0.02762 | False    |  670061504 | outside band; check ties and null discreteness |  8.333e-05 |   21581 |      200 | 4316200 |       0.5469  |
| D7        | GSM8979566   | BMKMANU S3000    | T4     | 0.02152 | False    |  670061504 | outside band; check ties and null discreteness |  0.005     |   21581 |      200 | 4316200 |       0.02609 |
| D7        | GSM8979566   | BMKMANU S3000    | T5     | 0.02445 | False    |  670061504 | outside band; check ties and null discreteness |  0         |   21581 |      200 | 4316200 |       0.3321  |
| D7        | GSM8979567   | BMKMANU S3000    | T2     | 0.01575 | False    | 1331261916 | outside band; check ties and null discreteness |  0.01      |   22058 |      200 | 4411600 |       0.5672  |
| D7        | GSM8979567   | BMKMANU S3000    | T3     | 0.02665 | False    | 1331261916 | outside band; check ties and null discreteness |  8.333e-05 |   22058 |      200 | 4411600 |       0.5476  |
| D7        | GSM8979567   | BMKMANU S3000    | T4     | 0.02103 | False    | 1331261916 | outside band; check ties and null discreteness |  0.005     |   22058 |      200 | 4411600 |       0.03733 |
| D7        | GSM8979567   | BMKMANU S3000    | T5     | 0.02425 | False    | 1331261916 | outside band; check ties and null discreteness |  0         |   22058 |      200 | 4411600 |       0.3315  |
| D7        | GSM8979568   | BMKMANU S3000    | T2     | 0.01762 | False    | 3174791578 | outside band; check ties and null discreteness |  0.01      |   21625 |      200 | 4325000 |       0.5326  |
| D7        | GSM8979568   | BMKMANU S3000    | T3     | 0.02916 | False    | 3174791578 | outside band; check ties and null discreteness |  8.333e-05 |   21625 |      200 | 4325000 |       0.5125  |
| D7        | GSM8979568   | BMKMANU S3000    | T4     | 0.02415 | False    | 3174791578 | outside band; check ties and null discreteness |  0.005     |   21625 |      200 | 4325000 |       0.03532 |
| D7        | GSM8979568   | BMKMANU S3000    | T5     | 0.02692 | False    | 3174791578 | outside band; check ties and null discreteness |  0         |   21625 |      200 | 4325000 |       0.2961  |

## Unavailable arms

Full table in [E2/tables/arms.tsv](../results/E2/tables/arms.tsv).

| dataset   | section_id   | platform         | arm     | ratio   | status   | reason               |
|:----------|:-------------|:-----------------|:--------|:--------|:---------|:---------------------|
| D2        | M1-1         | MERFISH/MERSCOPE | nuclear |         | skipped  | no_nuclear_counts    |
| D2        | M1-2         | MERFISH/MERSCOPE | nuclear |         | skipped  | no_nuclear_counts    |
| D2        | M1-3         | MERFISH/MERSCOPE | nuclear |         | skipped  | no_nuclear_counts    |
| D2        | M1-4         | MERFISH/MERSCOPE | nuclear |         | skipped  | no_nuclear_counts    |
| D2        | M2-1         | MERFISH/MERSCOPE | nuclear |         | skipped  | no_nuclear_counts    |
| D2        | M3-1         | MERFISH/MERSCOPE | nuclear |         | skipped  | no_nuclear_counts    |
| D2        | M3-2         | MERFISH/MERSCOPE | nuclear |         | skipped  | no_nuclear_counts    |
| D2        | M3-3         | MERFISH/MERSCOPE | nuclear |         | skipped  | no_nuclear_counts    |
| D2        | M3-4         | MERFISH/MERSCOPE | nuclear |         | skipped  | no_nuclear_counts    |
| D4        | B94_04       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | B94_20       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | B94_23       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | B95_24       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | B99_22       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | C12_01       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | C12_02       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | C12_03       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | C12_04       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | C12_05       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | C12_09       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | C12_10       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | C12_12       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | C27_11       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | C36_09       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | C36_10       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | C36_11       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | C44_06       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | C44_08       | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | Curio_001    | bead array       | foreign |         | skipped  | no_eligible_contrast |
| D4        | Curio_002    | bead array       | foreign |         | skipped  | no_eligible_contrast |

## Design coverage

Full table in [E3/tables/omissions.tsv](../results/E3/tables/omissions.tsv).

| dataset   | section_id   |   size | generator   | reason                                                                                                                                                                                                    | pilot   |
|:----------|:-------------|-------:|:------------|:----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|:--------|
| S1        | GSM9509138   |        |             | Eligible cells 27 below 1000                                                                                                                                                                              |         |
| D4        | B94_23       |        |             | Eligible cells 299 below 1000                                                                                                                                                                             |         |
| D4        | B95_24       |        |             | Eligible cells 196 below 1000                                                                                                                                                                             |         |
| D2        | M1-1         |     25 | scattered   | T7 No ligand-receptor pair passed `expr_prop=0.05`: the highest minimum subunit proportion is 0. Lower `expr_prop`. Note that `return_all_lrs=True` does not help here -- there is no score to fill the … | True    |
| D2        | M1-1         |     25 | fpp50       | T7 Please check if appropriate organism/ID type was provided! Allowed proportion (0.98) of missing resource elements exceeded (0.98). Too few features from the resource were found in the data. [A2m, A… | True    |
| D2        | M1-1         |     25 | transplant  | T7 No ligand-receptor pair passed `expr_prop=0.05`: the highest minimum subunit proportion is 0.04. Lower `expr_prop`. Note that `return_all_lrs=True` does not help here -- there is no score to fill t… | True    |
| D2        | M1-1         |   1600 | transplant  | All requested templates rejected                                                                                                                                                                          | True    |
| D2        | M1-1         |     25 | scattered   | T7 No ligand-receptor pair passed `expr_prop=0.05`: the highest minimum subunit proportion is 0.04. Lower `expr_prop`. Note that `return_all_lrs=True` does not help here -- there is no score to fill t… | False   |
| D2        | M1-1         |     25 | scattered   | T7 No ligand-receptor pair passed `expr_prop=0.05`: the highest minimum subunit proportion is 0.0294. Lower `expr_prop`. Note that `return_all_lrs=True` does not help here -- there is no score to fill… | False   |
| D2        | M1-1         |     25 | scattered   | T7 No ligand-receptor pair passed `expr_prop=0.05`: the highest minimum subunit proportion is 0.04. Lower `expr_prop`. Note that `return_all_lrs=True` does not help here -- there is no score to fill t… | False   |
| S1        | GSM9509134   |    400 | transplant  | Placed 24 of 200                                                                                                                                                                                          | False   |
| S1        | GSM9509135   |     25 | transplant  | Placed 132 of 200                                                                                                                                                                                         | False   |
| S1        | GSM9509135   |    100 | fpp         | No connected component large enough                                                                                                                                                                       | False   |
| S1        | GSM9509135   |    100 | transplant  | All requested templates rejected                                                                                                                                                                          | False   |
| S1        | GSM9509135   |    400 | fpp         | No connected component large enough                                                                                                                                                                       | False   |
| S1        | GSM9509135   |    400 | transplant  | All requested templates rejected                                                                                                                                                                          | False   |
| S1        | GSM9509136   |     25 | transplant  | Placed 179 of 200                                                                                                                                                                                         | False   |
| S1        | GSM9509136   |    100 | transplant  | All requested templates rejected                                                                                                                                                                          | False   |
| S1        | GSM9509136   |    400 | transplant  | All requested templates rejected                                                                                                                                                                          | False   |
| D4        | B94_04       |    400 | fpp         | No connected component large enough                                                                                                                                                                       | False   |
| D4        | B94_04       |    400 | transplant  | Placed 1 of 200                                                                                                                                                                                           | False   |
| D4        | B94_20       |    100 | transplant  | Placed 4 of 200                                                                                                                                                                                           | False   |
| D4        | B94_20       |    400 | fpp         | No connected component large enough                                                                                                                                                                       | False   |
| D4        | B94_20       |    400 | transplant  | All requested templates rejected                                                                                                                                                                          | False   |
| D4        | B99_22       |    100 | fpp         | No connected component large enough                                                                                                                                                                       | False   |
| D4        | B99_22       |    400 | fpp         | No connected component large enough                                                                                                                                                                       | False   |
| D4        | B99_22       |    400 | transplant  | All requested templates rejected                                                                                                                                                                          | False   |
| D4        | L1_Puck1     |    100 | transplant  | Placed 65 of 200                                                                                                                                                                                          | False   |
| D4        | L1_Puck1     |    400 | transplant  | All requested templates rejected                                                                                                                                                                          | False   |
| D4        | L2_Puck1     |    100 | transplant  | Placed 164 of 200                                                                                                                                                                                         | False   |

## Incomplete reference distributions

Full table in [E4/tables/failures.tsv](../results/E4/tables/failures.tsv).

| platform      | null   |   size | generator   | scenario    | reason                          |   clones |
|:--------------|:-------|-------:|:------------|:------------|:--------------------------------|---------:|
| BMKMANU S3000 | N0     |     25 | fpp         | corrupt     | Too few distinct boundary swaps |        1 |
| BMKMANU S3000 | N0     |     25 | fpp         | eligibility | No alternative cell type        |      600 |
| BMKMANU S3000 | N0     |    100 | fpp         | corrupt     | Too few distinct boundary swaps |        4 |
| BMKMANU S3000 | N0     |    100 | fpp         | eligibility | No alternative cell type        |      600 |
| BMKMANU S3000 | N0     |    400 | fpp         | corrupt     | Too few distinct boundary swaps |       33 |
| BMKMANU S3000 | N0     |    400 | fpp         | eligibility | No alternative cell type        |      600 |
| BMKMANU S3000 | N1     |     25 | fpp         | corrupt     | Too few distinct boundary swaps |        1 |
| BMKMANU S3000 | N1     |     25 | fpp         | eligibility | No alternative cell type        |      600 |
| BMKMANU S3000 | N1     |    100 | fpp         | corrupt     | Too few distinct boundary swaps |        4 |
| BMKMANU S3000 | N1     |    100 | fpp         | eligibility | No alternative cell type        |      600 |
| BMKMANU S3000 | N1     |    400 | fpp         | corrupt     | Too few distinct boundary swaps |       33 |
| BMKMANU S3000 | N1     |    400 | fpp         | eligibility | No alternative cell type        |      600 |
| BMKMANU S3000 | N2     |     25 | fpp         | corrupt     | Too few distinct boundary swaps |        1 |
| BMKMANU S3000 | N2     |     25 | fpp         | eligibility | No alternative cell type        |      600 |
| BMKMANU S3000 | N2     |     25 | scattered   | base        | 200 failures                    |      546 |
| BMKMANU S3000 | N2     |    100 | fpp         | base        | 200 failures                    |        2 |
| BMKMANU S3000 | N2     |    100 | fpp         | corrupt     | 200 failures                    |        1 |
| BMKMANU S3000 | N2     |    100 | fpp         | corrupt     | Too few distinct boundary swaps |        4 |
| BMKMANU S3000 | N2     |    100 | fpp         | eligibility | No alternative cell type        |      600 |
| BMKMANU S3000 | N2     |    100 | scattered   | base        | 200 failures                    |      598 |
| BMKMANU S3000 | N2     |    400 | fpp         | base        | 200 failures                    |      352 |
| BMKMANU S3000 | N2     |    400 | fpp         | corrupt     | 200 failures                    |      289 |
| BMKMANU S3000 | N2     |    400 | fpp         | corrupt     | Too few distinct boundary swaps |       33 |
| BMKMANU S3000 | N2     |    400 | fpp         | eligibility | No alternative cell type        |      600 |
| BMKMANU S3000 | N2     |    400 | fpp25       | fpp25       | 200 failures                    |      203 |
| BMKMANU S3000 | N2     |    400 | scattered   | base        | 200 failures                    |      600 |
| BMKMANU S3000 | N3     |     25 | fpp         | corrupt     | Too few distinct boundary swaps |        1 |
| BMKMANU S3000 | N3     |     25 | fpp         | eligibility | No alternative cell type        |      600 |
| BMKMANU S3000 | N3     |    100 | fpp         | corrupt     | Too few distinct boundary swaps |        4 |
| BMKMANU S3000 | N3     |    100 | fpp         | eligibility | No alternative cell type        |      600 |

## Limitations

Thresholds preceded real-data analysis and were not externally registered. The simulation parameters were chosen. Its relocation control knows the growth rule. Eligible-cell definition, neighbourhood structure and measurement error are linked. A clone confined to one region cannot identify a lineage effect conditional on location. Marker selection using in-situ interiors can retain both ambient RNA and tissue gradients. Sections can share donors, so a section bootstrap does not quantify between-donor variation. After-measurement spikes can overstate sensitivity. Published labels may have spatially correlated errors. Only one imaging study contributed clone labels. Software, file formats and missing independent references limited comparisons. Some citations rely on abstracts and supplied metadata. Dataset authors were not consulted.

## Outstanding work

The scope of each untested arm is recorded above. A causal attribution needs orthogonal measurements, independent tissue replicates and spatially overlapping lineages. Verify the matched references, all data terms and scoring fidelity before interpreting exploratory results.

## Literature

See [search record](LITERATURE.md) and [bibliography](../results/EL/bibliography.tsv).

## Self-assessment

- Breadth — yes

- Instrument — yes

- Real shapes — yes

- Mechanism — yes

- Remedy — no

- Positive control — no

- Re-analysis — no

- Reproducible — no

- No open deviation — yes

**5 of 9. Draft needs additional analyses.**
