# SPACECLONES — experiment 1

SPACECLONES tests how spatial sampling and transcript assignment affect the interpretation of clone-level expression differences in spatial transcriptomics.

**[Read the complete manuscript (PDF)](spaceclones/reports/FINAL_MANUSCRIPT.pdf)** · [Editable document](spaceclones/reports/FINAL_MANUSCRIPT.docx) · [Analysis and results](spaceclones/README.md)

## Files

- `SPACECLONES_PROJECT.md`: the complete protocol (version 2.0, autonomous). It is the only source of instructions for the work.
- `AGENTS.md` and `CODEX.md`: the same short note for the agent, pointing to the protocol.
- `spaceclones_toy_reference.py` and `toy_reference_expected.json`: the toy simulation of the protocol's Appendix A and its expected output, as files, for experiment E0.

## Status

The benchmark and follow-up analyses are complete. A [clean rebuild](spaceclones/reports/revision/rebuild.md) reproduced the original placements, comparison tables and decisions. The [submission assessment](spaceclones/reports/revision/READINESS.md) explains the three unresolved scientific criteria. The anonymous manuscript has not been submitted to a journal.

See the [protocol report](spaceclones/reports/FINAL_REPORT.md), [simulated review](spaceclones/reports/revision/REVIEW.md), [revision response](spaceclones/reports/revision/RESPONSE.md) and [reproduction guide](spaceclones/reports/revision/REPRODUCE.md). Downloaded datasets are excluded from Git.

## Running the toy alone

```
python spaceclones_toy_reference.py
```

It needs numpy and scipy, uses one core, and takes about two minutes. Its output should match `toy_reference_expected.json` (exactly with numpy 2.5.3 and scipy 1.18.1; within the tolerances of experiment E0 otherwise).
