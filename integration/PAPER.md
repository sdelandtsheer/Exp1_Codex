# Manuscript blueprint

**Working title** — Spatial sampling can mimic clonal expression differences in spatial transcriptomics

**Audience** — researchers interpreting lineage-resolved expression and developers of spatial inference methods. Write one benchmark paper organized around the scientific questions. Identify the two implementations in Methods and retain a crosswalk in the supplement. They share a protocol and some inputs, so avoid claims of independent biological replication.

## Main text

1. **Abstract, about 250 words.** Describe the difference between inherited expression and regional enrichment. Give unique donor, section and platform counts after deduplication. Report one paired compact–scattered difference with interval, observed coverage, the worst calibration result and held-out power if estimable. State the boundary of the claim. Keep the two historical ranges separate if pairing fails.
2. **Introduction, three paragraphs.** Start with a lineage at a stromal boundary. Define the causal question, the exchangeability assumption of unrestricted permutation and the distinction between local biology and transcript assignment. End with the three aims of quantifying inflation, discriminating mechanisms and testing remedies.
3. **Results I — Which observations can answer the question?** Show overlap of template donors, recipient tissues and biological replicates. Describe attrition before effect sizes. Explain why 15 and 33 sections cannot simply be added. Table 1 gives eligibility and assay resolution.
4. **Results II — Geometry and apparent lineage effects.** Show the historical primary estimates beside the harmonized benchmark. Separate individual genes from summed neighbouring-cell markers. Include scattered labels, depth sensitivity, cell-type effects and spatial variance. Discuss misassignment only to the extent supported by direct contrasts.
5. **Results III — What is the experimental unit?** Present the blocked KP region analysis if M0 and M4 verify it. Display all split results alongside shuffled controls and the effect of replacing spots with regions. Discuss possible circularity and lack of independent genotype labels. Move this entire example to the supplement if the grouping cannot be reconstructed. Use R3 to quantify the design consequences.
6. **Results IV — When does relocation work?** Explain the two historical decisions with their differing coverage rules. Show unchanged native results followed by harmonized shifts and the known-law control. Include simulations where no method is usable. Show nominal and equal-error power side by side, then held-out calibration and transfer.
7. **Results V — Relevance to published studies.** Report the PEtracer reconstruction and contradictory ranking criterion, the pathology control and any qualifying independent validation. Claims about published discoveries depend on a successful source replication and a validated correction.
8. **Discussion.** Lead with what spatial confounding can explain. Cover the roles of tissue boundaries, the sampling law, assay depth and marker choice. Explain why aggregate calibration can hide failures. Give practical guidance on experimental units, obtaining independent replicates, testing a plausible placement law and reporting failures. Address limited donor counts and post hoc choices.
9. **Methods and declarations.** Define the unit of analysis before the formulas. Include datasets and reuse terms, template and mask generation, scoring, nulls and ties, error and power estimands, uncertainty, missingness, sensitivity analyses and computational provenance. Verify authorship, permissions, AI assistance disclosures, funding and conflicts with the authors before release.

## Display plan

| Display | Panels and inputs | Required check |
|---|---|---|
| Fig. 1 | Same tissue with scattered, compact, transferred and jointly shifted labels. Sampling and eligibility diagram from M0–M1. | Same coordinates, scale and expression background. Highlight unplaceable shapes. |
| Fig. 2 | Historical estimates as separate series, then paired M1 rates by endpoint and platform, section points and donor summaries. | Label the 5% line and interval unit. No pooled cross-study estimate. |
| Fig. 3 | Autocorrelation, variance inflation, boundary exposure, depth and nucleus-only contrasts. Claude E3 and Codex E3 followed by M1. | Distinguish observed associations from manipulations. |
| Fig. 4 | KP region map, true and shuffled assignment distributions, spot and region discoveries, R3 replication trade-off. | Use only audited units. If D6 fails, show the replication simulation and independent controls. |
| Fig. 5 | Feasibility flow and platform × scenario calibration matrix. Show independent shifts, joint shifts and oracle. | Distinct symbols for structural gaps, failed draws and observed rates outside bands. |
| Fig. 6 | Paired ROC, detection at nominal and matched error, held-out rates and coverage by donor. | Identify training and evaluation sets. Show achieved error beside power. |
| Table 1 | Unique donors, sections, technologies, templates, cells or spots, eligible and successful placements. | Counts reconcile to the accession crosswalk. |
| Table 2 | Method, assumptions, evaluable fraction, worst-stratum error, held-out detection, scope of recommendation. | Every claim resolves to a table row and analysis version. |

## Supplement and release decisions

- S1 protocol history, dated deviations, overlapping samples, original decisions and changes in estimands. S2 schema, algorithms, boundary examples and unit tests. S3 all endpoint and geometry strata with failures. S4 D6 label audit, failed pooled negative control, exact split rules and multiplicity. S5 transfer, calibration, power curves and simulation precision. S6 published statistics, controls and excluded data. S7 environments, manifests, build instructions and claim ledger.
- **If transfer succeeds**, specify the exact validated domain, performance and cost of obtaining spatial references. **If mixed**, make the coverage and calibration limits a main result. **If matching is impossible**, report two parallel implementations and explicitly withhold a head-to-head efficacy conclusion.
- Avoid “clones are pseudoreplicates” as a universal title. Avoid saying that all discoveries are artefacts, that localization identifies ancestry, or that a simulated oracle is available on observational tissue. The stronger manuscript comes from resolving the assumptions behind the disagreement.
