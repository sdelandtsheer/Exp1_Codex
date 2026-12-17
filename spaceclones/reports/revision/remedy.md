# Spatial matching improved detection in one setting but did not transfer reliably

**The remedy criterion remains unmet.** No method covered the full calibration grid. On identical 100-cell masks, every spatial candidate also fell below half the unrestricted detection rate across the original benchmark. These are separate limitations. The [original gate](../../results/revision/remedy/original_gate.json) retains H4 as refuted and formal conservatism as unevaluable because no method was selected.

## Audit of the original evidence

Each method faced 30 platform-by-scenario combinations. The table counts complete combinations, then complete combinations outside the wider 2–10% band. Detection is measured at the 20% spike on the subset of 18,377 size-100 masks evaluable by each candidate and its unrestricted comparator N0.

| Method | Complete | Outside 2–10% | Matched masks | Detection | N0 detection |
|---|---:|---:|---:|---:|---:|
| N1 regrowth | 14 | 7 | 17,777 | 4.03% | 16.49% |
| N2 rigid relocation | 1 | 1 | 9,599 | 5.22% | 22.81% |
| N3 reflected shift | 17 | 4 | 18,377 | 6.66% | 16.18% |
| N4 matched controls | 0 | 0 | 3,325 | 8.73% | 18.66% |

N4 has no complete combination on which to assess that band. N5 was untested. Restricting all methods to the same 1,602 masks or pooling all clone sizes also left every candidate below half of N0. [Coverage](../../results/revision/remedy/original_coverage.tsv) · [Matched counts and detection](../../results/revision/remedy/original_power.tsv)

## What changes when the same features are tested before and after injection?

The [post hoc plan](remedy_design.md) paired each method with N0 and separately required all five methods to succeed. Every archived score rank and seeded gene spike count reproduced on the 10,995 matched method–mask pairs from 2,453 transferred shapes in eight sections. We retained the original 199-draw comparisons conditional on success at both resolutions. There were 1,256 original failures and 14 additional failures at 399 draws. [Cohorts](../../results/revision/remedy/cohorts.tsv) · [Failures](../../results/revision/remedy/coverage.tsv)

![False positives and paired increases in detection for the same D2 masks](../../results/revision/remedy/paired_d2.png)

The two descriptive checks are a 3–7% false-positive rate at nominal 5% and detection of a 20% spike at least half as often as N0 on the same masks. The spike adds Poisson counts proportional to each cell's smoothed expectation. Panels comprise 50 seeded intrinsic genes and a separate sum of foreign markers per neighbouring cell type.

For **400-cell D2 shapes**, matched controls were feasible on 437 of 600 masks. Rejection for the intrinsic genes rose from 4.54% to 20.05% after the 20% spike. Scrambling rose from 29.91% to 34.34%. Matching gained 3,646 calls and lost 259 among 21,850 tests. Its net increase exceeded scrambling's by 11.07 percentage points (95% section bootstrap interval 8.13 to 12.49). All three original sections came from one mouse. The summed-marker rate rose from 4.17% to 16.98%, but the margin above half of N0 changed sign when individual sections were omitted.

At **100 cells**, no method met both point checks on both feature panels on any platform. Only N2 on the D2 summed scores met both checks on a single panel. Its false-positive rate was 3.67% and detection was 7.07% versus 13.56% for N0. The margin over half of N0 was only 0.30 points (95% interval −1.11 to 1.03). Xenium and Slide-tags provided no additional qualifying size-specific comparison. Slide-tags had no masks shared by all five methods. [All effects and sizes](../../results/revision/remedy/paired_rates.tsv) · [Section omissions](../../results/revision/remedy/omitted_sections.tsv) · [Figure values](../../results/revision/remedy/paired_d2.tsv)

## Transfer to six additional D2 sections

We drew 2,400 fresh 100-cell labels across three mice, split equally between growth and growth with 25% dispersion. Of 12,000 method–mask pairs, 11,676 succeeded. **No candidate met both checks for either endpoint under either generator**, including on the intersection of all methods. N4's intrinsic false-positive rates were 6.13% and 4.94%, respectively. Its detection rates of 12.74% and 10.63% fell below half of N0's 32.40% and 31.73%. On summed markers N4 cleared the detection reference but rejected 11.15% and 7.65% without a spike. The corresponding 95% animal bootstrap intervals were 10.40–13.45% and 7.41–8.55%. Both rates stayed above 7% in every single-section omission. [Paired results](../../results/revision/remedy/paired_20.tsv)

These are descriptive checks with few biological replicates. The additional sections were outside the primary E4 grid but had contributed to earlier project stages. Their masks also used a different growth model. The observed change cannot isolate a tissue effect. Injections into summed markers are hypothetical count increases with matching covariates held fixed. Reference overlaps were updated, but injected counts experienced no misassignment. The paired increase measures response to injection and cannot certify real biological sensitivity. No method was tuned or selected.

Run `python -m spaceclones.revisit_remedy` in the project environment to regenerate the tables and figure. [Inputs and seeds](../../results/revision/remedy/inputs.json) · [Section checkpoints](../../results/revision/remedy/sections/)
