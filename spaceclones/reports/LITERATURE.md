# Literature screen

The protocol requires both spatial transcriptomic data with clone or lineage labels and a test or null that keeps the spatial arrangement of relatives. The search is a check for prior work. Its coverage cannot establish priority.

The background check identified [Weine and colleagues’ SOUR preprint](https://pubmed.ncbi.nlm.nih.gov/43100436/). Its abstract reports a joint estimate of spatial and lineage contributions to gene expression and reduced confounding in simulations and spatial lineage data. Only those abstract-level claims are eligible for the manuscript.

For screening, the [indexed methods and figure descriptions](https://pmc.ncbi.nlm.nih.gov/articles/PMC13803403/) describe simulations with observed cell positions and ancestry held fixed. Simulating spatial variation without a lineage effect preserves clone geometry under the null. The authors evaluated existing tests in this setting. That meets the protocol’s overlap criterion. It leaves a distinct question about how transcript misassignment affects a test based on relocating labels. This project should be presented as an independent benchmark.

The [source table](../results/EL/bibliography.tsv) records the scope of each reference check. The [screening decision](../results/EL/screen.json) retains the preprint identifier. The [prescribed queries](../results/EL/queries.tsv) define the gate checks. The SOUR preprint and any later revisions need a human check before submission.

## G2 refresh

The three exact queries ran individually on the public web on 16 December 2026 at 00:48 UTC. The [query log](../results/EL/queries.tsv) counts returned links, including duplicate records, not independent publications. The [screening file](../results/EL/screen.json) preserves their order. The review used indexed excerpts, abstracts and available methods. It applied no date or domain filters.

* The first search retrieved [SpaceBar](https://pmc.ncbi.nlm.nih.gov/articles/PMC11844362/), whose score uses scrambled clone assignments, and [SPACE-seq](https://www.sciencedirect.com/science/article/pii/S1934590926002274), whose spatial readout alone does not establish a geometry-preserving null.
* The second search independently recovered [SOUR](https://pmc.ncbi.nlm.nih.gov/articles/PMC13803403/) and confirmed the screening decision. The [SUMMIT preprint](https://pmc.ncbi.nlm.nih.gov/articles/PMC12338592/) tests for clustering against a scattered baseline. The [Pycea record](https://pmc.ncbi.nlm.nih.gov/articles/PMC13734084/) discusses spatial clades without establishing a qualifying test in the retrieved text.
* The third search retrieved [cellAdmix](https://www.nature.com/articles/s41588-025-02497-4) on segmentation and [ClonalGE](https://pmc.ncbi.nlm.nih.gov/articles/PMC13681668/) on clone-specific expression. A publisher full-text lookup for ClonalGE failed. The indexed PubMed Central text described a permutation to align predicted topics with known clones. That procedure does not establish spatial null calibration.

The overlap flag remains true. No additional qualifying study was confirmed. This is a conservative screening judgement about preserving the observed spatial arrangement under simulation. It does not imply that SOUR introduced a clone relocation test.

## G4 refresh

On 16 December 2026 at 02:20 UTC the same three queries ran again, with the same search settings. The first search returned the same links. The second again retrieved the [SOUR preprint](https://pmc.ncbi.nlm.nih.gov/articles/PMC13803403/) and also returned [Spatio-DARLIN](https://pubmed.ncbi.nlm.nih.gov/42373956/). A publisher text search failed for Spatio-DARLIN. The PubMed abstract describes clonal mapping and tissue patterns, with insufficient detail to establish a qualifying null. The third search also retrieved [MisTIC](https://pmc.ncbi.nlm.nih.gov/articles/PMC12724677/), which addresses misassigned transcripts. Its retrieved text offered no evidence of a test that preserves clone structure.

The searches confirmed the earlier decision to frame the study as an independent benchmark. No additional qualifying work was identified. The short interval between checks and substantial overlap in indexed records limit how much new evidence the repeat could supply.
