# Optimal sampling, singular chains and recovery frontiers

**Gabriel Magalhães Nunes Guimarães** · [ORCID 0000-0001-6289-2233](https://orcid.org/0000-0001-6289-2233) · Preprint, version 1.0.0 · 29 December 2026 · [CC-BY-4.0](https://creativecommons.org/licenses/by/4.0/)

[Read the preprint](recovery-frontiers.pdf) · [LaTeX source](recovery-frontiers.tex)

[Zenodo record](https://zenodo.org/records/25769864) · Version DOI (v1.0.0): [10.5281/zenodo.25769864](https://doi.org/10.5281/zenodo.25769864) · Concept DOI (all versions): [10.5281/zenodo.25769863](https://doi.org/10.5281/zenodo.25769863)

## Abstract

We present six investigations on optimal sampling, singular rational chains, nested approximation and the preservation of decisions. For noisy arithmetic sampling, an explicit deletion rule attains the exact minimax error, and a directional analysis describes recovery when the channels disagree. We classify the singular locus of a depth-three family of rational difference chains. For nested rational approximation, we construct instances in which optimal orderings change repeatedly and determine the sharp worst nesting exponent when refits may use any nonnegative residues. Finally, we characterize the rational networks that preserve a classifier's decisions and determine an exact precision threshold on a specified grid.

## Six investigations

1. **Exact minimax interpolation with several extra readings** ([multiple.tex](multiple.tex)). An explicit rule chooses which member of each pair to omit while retaining the exact minimax error. At degree 339, with an exact anchor, 106 additional noisy readings are necessary and sufficient to reduce the error below one percent of the reference minimax error with 678 noisy observations. Every step through 168 additional readings strictly decreases the risk for this orbit, error box and target.
2. **Depth three. Reciprocal resonances and the singular locus** ([resonance.tex](resonance.tex)). A smooth singular curve, a transverse pair of curves and an isolated reduced zero occur within one family of rational difference chains.
3. **How a mismatch between channels changes selection** ([mismatch.tex](mismatch.tex)). A formula describes every coefficient direction, with matching bounds when two nuisance functions differ.
4. **Repeated changes in the optimal ordering** ([changes.tex](changes.tex)). Constructions force linearly many changes or a growing number of distinct lists. Their maxima remain open.
5. **Nonnegative residues chosen anew at each budget** ([positivefit.tex](positivefit.tex)). The worst nesting exponent is $\lfloor(n-1)/3\rfloor$ when the refit may give up exactness.
6. **When preserving the winner forces identical parameters** ([sharing.tex](sharing.tex)). Winner preservation forces identical parameters in three branches. On the specified grid, at 12 fractional bits, 16 of 4,225 sets of maximizers change, although every changed set still contains an original maximizer.

## Companion preprint

For each fixed continued-fraction digit $m\ge 1$, the temporal central limit theorem for paired reciprocal Sudler products is proved in a separate preprint, also available on [GitHub](https://github.com/gabrielguimaraessani/paired-sudler-clt):

- Gabriel Magalhães Nunes Guimarães, [*A temporal central limit theorem for paired reciprocal Sudler products*](https://doi.org/10.5281/zenodo.25769393), Preprint, version 1.0.0, December 29, 2026, DOI: [10.5281/zenodo.25769393](https://doi.org/10.5281/zenodo.25769393).

## Preceding preprints

- Gabriel Magalhães Nunes Guimarães, [*The Sharp Price of Nested Rational Approximation*](https://doi.org/10.5281/zenodo.25764914), Preprint, version 1.0.0, December 29, 2026, DOI: [10.5281/zenodo.25764914](https://doi.org/10.5281/zenodo.25764914).
- Gabriel Magalhães Nunes Guimarães, [*Arithmetic Sampling and Noise Amplification along Quadratic Irrational Orbits*](https://doi.org/10.5281/zenodo.25765169), Preprint, version 1.0.0, December 29, 2026, DOI: [10.5281/zenodo.25765169](https://doi.org/10.5281/zenodo.25765169).
- Gabriel Magalhães Nunes Guimarães, [*Sensitivity, Heights and Resonances of Ordered Rational Difference Chains*](https://doi.org/10.5281/zenodo.25765397), Preprint, version 1.0.0, December 29, 2026, DOI: [10.5281/zenodo.25765397](https://doi.org/10.5281/zenodo.25765397).
- Gabriel Magalhães Nunes Guimarães, [*Decision boundaries under linear compression*](https://doi.org/10.5281/zenodo.25764442), Preprint, version 1.1.0, December 29, 2026, DOI: [10.5281/zenodo.25764442](https://doi.org/10.5281/zenodo.25764442).

## Reproduction

Use Python 3.12 with assertions enabled. The reference computation used Linux x86-64. Install pdfLaTeX with Latin Modern and the packages listed in `layout.tex`. On Debian or Ubuntu:

```sh
sudo apt-get install texlive-latex-extra texlive-fonts-recommended lmodern poppler-utils
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
```

Run from the repository root:

```sh
sha256sum -c SHA256SUMS
python3 reproduce.py
python3 reproduce.py --pdf
pdfinfo recovery-frontiers.pdf
```

The default command verifies the checksum manifest, runs the seven verification programs in a temporary directory, compares the seven regenerated CSV files with the distributed data, and rebuilds `overview.pdf` and `masks.pdf`. The `--pdf` option also compiles `recovery-frontiers.tex` twice with the regenerated figures and fails if the final LaTeX log contains warnings, undefined references or box warnings.

Rebuilt documents are written to `build/`. The distributed files remain unchanged, so the checksums can be verified again after reproduction. Run `python3 reproduce.py --hashes-only` to check only the manifest, or `python3 reproduce.py --edited --pdf` to skip snapshot hashes after local edits. To regenerate only the distributed figures, run `python3 figures.py` from the repository root. To compile the manuscript directly with the distributed figures, run `pdflatex recovery-frontiers.tex` twice. No bibliography processor is needed.

| Section | Verification program | Reference output | Rows | Evidence |
| --- | --- | --- | ---: | --- |
| 1 | `multiple_check.py` | `multiple.csv` | 72 | Arb enclosures for selected cases |
| 1 | `sweep_check.py` | `sweep.csv` | 168 | Consecutive budgets with rigorous mask and risk tests |
| 2 | `resonance_check.py` | `resonance.csv` | 15 | Symbolic identities and rational paths |
| 3 | `mismatch_check.py` | `mismatch.csv` | 128 | Numerical linear programs, including checks in a second basis |
| 4 | `changes_check.py` | `changes.csv` | 159 | Exact finite constructions and subset comparisons |
| 5 | `positivefit_check.py` | `positivefit.csv` | 12 | Exact examples on integer sites |
| 6 | `sharing_check.py` | `sharing.csv` | 18 | Integer and rational implementations of rounding |

The two sampling tables overlap, and the 572 data rows are not independent experiments. For `mismatch.csv`, the first four columns must match exactly; diagnostic columns allow relative tolerance $2\times10^{-7}$ or absolute tolerance $10^{-8}$. All other cells require textual equality. PDF metadata and binary contents may vary between environments. Direct execution of an individual verification program writes a CSV in the current working directory. Finite computations have different levels of rigor, as described in the manuscript.

Preserve the dotfiles when copying the repository. `SHA256SUMS` covers every distributed file except itself.

## Citation

Use [CITATION.cff](CITATION.cff) or [CITATION.bib](CITATION.bib):

```bibtex
@unpublished{Guimaraes2026RecoveryFrontiers,
  author = {Guimarães, Gabriel Magalhães Nunes},
  title = {{Optimal sampling, singular chains and recovery frontiers}},
  year = {2026},
  month = dec,
  note = {Preprint, version 1.0.0, 2026-12-29. License: CC-BY-4.0. Concept DOI (all versions): 10.5281/zenodo.25769863. Zenodo record: https://zenodo.org/records/25769864},
  doi = {10.5281/zenodo.25769864},
  url = {https://doi.org/10.5281/zenodo.25769864}
}
```

## AI assistance

Generative AI assisted with mathematical derivations, exposition, code generation and checks.

## License

The manuscript, source code, figures and data are licensed under the [Creative Commons Attribution 4.0 International License (CC-BY-4.0)](https://creativecommons.org/licenses/by/4.0/). See [LICENSE](LICENSE) for the full text.
