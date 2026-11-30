# What Can a Missed Quantum-Switch Trial Tell Us?

This repository contains the manuscript, LaTeX source, and offline reproduction package for Erno Pirinen’s *What Can a Missed Quantum-Switch Trial Tell Us? Record Survival, Sharp Detection Boundaries, and Exact Loss Accounting*, version 0.8.5. The published record is on [Zenodo](https://doi.org/10.5281/zenodo.24690446).

- [Read the manuscript](quantum-switch-v0.8.5-reproduction/paper/quantum-switch-record-survival-v0.8.5.pdf).
- [Build the LaTeX source](quantum-switch-v0.8.5-reproduction/paper/tex/README.md).
- [Find the evidence for each claim](quantum-switch-v0.8.5-reproduction/paper/CLAIM_MAP.md).

## Reproduce the results

Run with CPython 3.10 or later. The default replay uses the standard library and bundled inputs offline.

```sh
cd quantum-switch-v0.8.5-reproduction
python3 -I -S -B verify.py
```

The [reproduction package README](quantum-switch-v0.8.5-reproduction/README.md) describes the exact checks and the optional Lean replay.

## Reuse

The original verification code is [MIT licensed](quantum-switch-v0.8.5-reproduction/archives/LICENSES/MIT.txt). The original manuscript and figures use [CC BY 4.0](quantum-switch-v0.8.5-reproduction/archives/LICENSES/CC-BY-4.0.txt). The reused Dryad data are under CC0 1.0. See the [reuse notice](quantum-switch-v0.8.5-reproduction/archives/REUSE.md) for attribution and third-party terms.

## AI use

Erno Pirinen directed the research, designed the workflow, and requested independent checks. GPT-6.2 Astra, Claude Opus 5.5, Claude Fable 5.2, and Gemini 4 Neon contributed derivations, computations, drafting, and cross-checks. OpenAI Codex assisted with typesetting, checks, and figures. The manuscript details each system’s contribution in §6.2.
