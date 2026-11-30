# v0.8.5 quantum-switch reproduction package

Run from the extracted package directory with CPython 3.10 or later.

```sh
python3 -I -S -B verify.py
```

The command uses the Python standard library and the bundled scientific inputs offline. It checks the paper, package manifest and pinned scientific archives, then runs the five exact checks in [`core-replay-v04-five.tar.gz`](archives/core-replay-v04-five.tar.gz), two additional four-map LP panels and their shared-score check, the clean and noisy ordinary Bell endpoints, and a separate noisy projection at `C = 2/5`. The [claim map](paper/CLAIM_MAP.md) locates the results in the manuscript and identifies which arguments are analytic. The [Bell evidence notes](bell/README.md) describe the exact certificates and the primary literature.

The scientific checks use exact rational or algebraic arithmetic, with outward-rounded intervals for the finite-sample horizon.

For the optional formal checks, supply the native Lean 4.24.0 binary and a prepared Mathlib checkout at `f897ebcf72cd16f89ab4577d0c826cd14afaafc7` with compiled imports and the archived dependency pins.

```sh
python3 -I -S -B verify.py --lean PATH_TO_LEAN --mathlib PATH_TO_MATHLIB
```

The original Lean drivers check tool and lock metadata. Bash is required on that route. Use repeatable `--theorem-extra` or `--supplement-extra` for additional compatible imports. See the Lean archive README for the exact pins. The default command skips Lean and the separate supplementary checks described in the claim map.

## Paper and LaTeX source

The [v0.8.5 manuscript](paper/quantum-switch-record-survival-v0.8.5.pdf) is the copyedited journal-style LaTeX edition. The [build instructions](paper/tex/README.md) accompany the source, references, tables and figures in `paper/tex/`. The scientific verifier runs independently of the TeX build.

## Package provenance and rights

Both scientific tar archives, their reuse notices, the added panel inputs and expected panel results retain the frozen scientific bytes. The adapted panel verification code checks the exact models and witnesses, and each panel reproduces its expected result byte-for-byte. The [equivalence note](EQUIVALENCE.md) documents those adaptations. The Bell replay uses three exact rational certificates and the physical models in the frozen archive. It verifies the supplied local mixtures without rerunning the numerical certificate search.

The [reuse statement](archives/REUSE.md) and [license texts](archives/LICENSES/) accompany the original scientific tarballs. The frozen five-check archive embeds the unmodified Dryad version 448155 ZIP at `data/data/dryad_10.5061_dryad.8kprr4z24_v448155.zip`. Its SHA-256 is `72776dfd0d907881d8c13cb391d1b2a61dd82fb06a17a53b13d350b02971d83f`. The reuse statement gives the data attribution.

The following terms for the v0.8.5 additions are proposed for approval by Erno Pirinen upon publication. The original Python verification code, including the launcher and adapters, would use the [MIT License](archives/LICENSES/MIT.txt). The original manuscript, LaTeX source, tables, figures and explanatory documentation would use [Creative Commons Attribution 4.0 International](archives/LICENSES/CC-BY-4.0.txt). Credit Erno Pirinen and the contributors identified in the paper, retain the applicable notices and indicate changes. These terms cover material for which the project holds rights. Third-party material and external software retain their own terms. The Dryad deposit remains under CC0 1.0, with attribution in the reuse statement above.
