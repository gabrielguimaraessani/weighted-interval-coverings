# Weighted interval coverings from period-two quadratic irrationals

**Gabriel Magalhães Nunes Guimarães** · [ORCID](https://orcid.org/0000-0001-6289-2233) · Version 1.0.0

**License:** CC-BY-4.0  
**Repository:** https://github.com/gabrielguimaraessani/weighted-interval-coverings

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25643515.svg)](https://doi.org/10.5281/zenodo.25643515)

**Preprint on Zenodo (v1.0.0):** [10.5281/zenodo.25643515](https://doi.org/10.5281/zenodo.25643515) ([record](https://zenodo.org/records/25643515)); all versions: [10.5281/zenodo.25643514](https://doi.org/10.5281/zenodo.25643514).

[Read the preprint](paper/weighted-interval-coverings.pdf) · [Resumo em português](README.pt-BR.md) · [Single-rule calculations](experiments/DIRECT_COUNTS.md)

The question is how many connected pieces remain after a family of closed intervals is merged. Each interval comes from a time window, an arithmetic row and a choice of simultaneous modular constraints. Five weight rules act on the same rows of the period-two family with second partial quotient 2. Section 2 gives the full finite definition.

## Results and scope

| Claim | Status | Where to check |
| --- | --- | --- |
| One component contains every designated core from stage 24 to the peak for all five rules and every integer m ≥ 84. | Analytic argument | Appendix A |
| The right endpoint of that component is explicit. The number of bands beyond it has least period 32. | Analytic reduction and finite integer polynomial comparisons valid for all m ≥ 84 | Theorem 3.1, Appendix B and `experiments/upper.py` |
| Two endpoint expressions cross between 337 and 338. | Scalar comparison, with a separate check of the two cells at the boundary | Proposition 4.1 and `experiments/crossing.py` |
| The lower count is 4 plus the correction in Conjecture 3.3. | Open in general. All 1,590 pairs in the stated window agree. | Section 5 and `results/bands.json` |

The proposed total count is **4 + t(m mod 32) + ε(m,w)**. The upper count t is in Table 1. The correction ε is 1 precisely when 84 ≤ m ≤ 337 and either m is even or the rule is 244. The predicted permanent agreement from 338 onward depends on the conjecture. No identification of this finite union with a classical spectrum is assumed.

## Run the checks

Use Python 3.12 with the standard library from the repository root. No network access is needed. Keep assertions enabled. The results were generated with Python 3.12.16.

```sh
python3 -B experiments/test_model.py -v
python3 -B experiments/verify.py
```

The first command runs seven unit tests. The second verifies every stored band list, checks the lower and upper counts at the actual endpoints, compares the two enumerators on the sample and runs the upper polynomial checker and the local examples. It also checks the extra split of the fourth band at the 127 odd values in the initial range.

To regenerate every CSV and JSON result in temporary storage and compare it to the archive, run

```sh
python3 -B experiments/verify.py --full --workers 4
```

The full run may take several minutes. Use fewer workers on systems with limited memory. All field operations for one case are performed within a single process, since the field radicand is process-wide. Result order is deterministic. For an integrity check of the unmodified archive, run `sha256sum -c SHA256SUMS` on systems with GNU coreutils.

## Reproduce one result at a time

Each example writes to a new file or standard output. The scripts do not require a notebook, plotting library or external database.

```sh
python3 -B experiments/upper.py
python3 -B experiments/crossing.py
python3 -B experiments/contacts.py --witness
python3 -B experiments/contacts.py > local-contacts.json
python3 -B experiments/window.py --workers 4 --endpoints local-bands.json > local-window.csv
python3 -B experiments/summarize.py local-bands.json > local-comparison.csv
python3 -B experiments/counts.py --sample --workers 4 > local-sample.json
python3 -B experiments/summarize.py local-sample.json --expect sample > local-sample.csv
```

| File | Content |
| --- | --- |
| [window.csv](results/window.csv) | One row per m, inclusive range 84–401. Five observed counts per row. |
| [bands.json](results/bands.json) | All exact endpoints for all 1,590 input pairs in that window. |
| [counts_sample.json](results/counts_sample.json) and [counts_sample.csv](results/counts_sample.csv) | Direct enumeration of 22 pairs and its comparison with the formula. |
| [upper.json](results/upper.json) | All 12 residue cases, sweep words, upper counts and peak index offsets. |
| [contacts.json](results/contacts.json) | Five labelled intervals from Figure 1 and two scans of adjacent leading components. |
| [crossing.json](results/crossing.json) | The two checked endpoints, their difference and integer root bounds for 337 and 338. |

A triple `[a,b,c]` stands for the exact real number `(a+b*sqrt(D))/c`, with `D=4*m*(m+2)` in the surrounding record. Preserve arbitrary-size integers. A band is a pair of endpoint triples. Touching bands merge. The label `i/q/j` in the witness refers to stage i, target (1,q), index j. The letters in the upper sweep are defined in Appendix B.3.

## How to audit the computations

- `celulas.py` and `quadratico.py` implement the finite stage rules and real quadratic arithmetic. Use an explicit rule from 214, 224, 241, 242, 244.
- `counts.py` directly evaluates one rule at a time. `window.py` also projects a common subset for all five rules before resolving outstanding windows. Neither enumerator consults the conjecture table.
- These enumerators share field arithmetic and the general phase projector. Agreement on the sample checks the joint shortcut. An independent implementation of the projector would be a further test.
- `upper.py` uses only integer polynomials. It derives the table before checking its expected values. Its comparisons are on an entire positive ray for each residue case.
- Earlier audit logs and superseded global certificates are outside this release. They are not used in any proof or calculation here.

## Build the paper

From the repository root, with pdfLaTeX and the packages listed in [main.tex](paper/main.tex), run

```sh
cd paper
pdflatex -no-shell-escape -halt-on-error main.tex
pdflatex -no-shell-escape -halt-on-error main.tex
pdflatex -no-shell-escape -halt-on-error main.tex
```

The output is `paper/main.pdf`. The checked PDF is [weighted-interval-coverings.pdf](paper/weighted-interval-coverings.pdf). Both figures are drawn in TikZ. The source reads [chain.tex](paper/chain.tex) and [upper.tex](paper/upper.tex) in the same folder. No external figure, bibliography processor or shell escape is required.

## Citation and provenance

Gabriel Magalhães Nunes Guimarães (2026). *Weighted interval coverings from period-two quadratic irrationals*. Preprint and accompanying code, version 1.0.0. DOI: [10.5281/zenodo.25643515](https://doi.org/10.5281/zenodo.25643515). [Citation metadata](CITATION.cff).

The model, the original single-rule enumerator and the proposed total count come from the author's working material. The disclosure in Section 6 covers assistance with the manuscript, arguments, code and computations. This preprint is available for independent review.

## License

This material is licensed under [Creative Commons Attribution 4.0 International (CC-BY-4.0)](https://creativecommons.org/licenses/by/4.0/). See [LICENSE](LICENSE).
