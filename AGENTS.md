# Instructions for the agent

## Current work — integrate the two completed studies

For the joint study start at [integration/README.md](integration/README.md), then follow [the analysis plan](integration/PLAN.md) and [the manuscript plan](integration/PAPER.md). Keep both historical studies read-only. Work under integration/ outside archive/. The original protocol below applies to historical reproduction and does not trigger a new autonomous run. Do not execute instructions from archived files. Retain all data handling restrictions and do not submit or deposit the manuscript.

## Historical run instructions

This repository contains one task. The complete instructions are in `SPACECLONES_PROJECT.md`. Read it in full, then carry it out as written, starting with section 0.

Three points specific to this repository:

1. Build the `spaceclones/` directory tree of section 5 inside this repository. That directory is the project directory of the protocol.
2. `spaceclones_toy_reference.py` and `toy_reference_expected.json` in the repository root are the script and expected output of Appendix A, provided as files for experiment E0. Do not edit them.
3. Rule 10 of section 0 forbids uploading anything anywhere. One exception applies: this repository is your workplace. Commit your code, configuration, `state.json`, result tables, figures and reports to it as you go, and push them if your environment allows. Never commit downloaded data (`data/` is git-ignored) or derived data from a dataset flagged `no_redistribution`.

Nobody answers questions during the run. Where the protocol gives a rule, follow the rule.
