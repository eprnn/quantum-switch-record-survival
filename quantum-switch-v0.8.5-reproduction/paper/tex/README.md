# What Can a Missed Quantum-Switch Trial Tell Us?

LaTeX sources for the single-column preprint by Erno Pirinen, version 0.8.5, 30 November 2026. The manuscript date is printed on the title page. The revision identifier is recorded in the package metadata. Sections 1–6 and Appendices A–C retain their numbering. The AI use disclosure is in Section 6.2.

Open `main.tex` as the root document. To build with TeX Live and latexmk, run the following command in this directory.

```sh
latexmk -xelatex main.tex
```

Alternatively, run `tectonic main.tex` with Tectonic. The fonts, bibliography and cross-references use standard LaTeX packages. The bibliography is included directly. No BibTeX process, code execution or figure generation is required.

The `figures/` directory contains the three original illustrations in print-ready formats. The `tables/` directory contains the eight editable LaTeX tables. The accompanying reproduction archive contains the numerical evidence, verification command and formal proof supplements.

For a byte-identical rebuild of the distributed PDF, use Tectonic 0.16.9 with its default v33 bundle and set the environment variable `SOURCE_DATE_EPOCH=1796032800` before compiling.
