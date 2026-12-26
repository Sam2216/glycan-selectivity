# Glycan Selectivity

Can a glycan-binding reagent distinguish Neu5Gc from Neu5Ac when the rest of the glycan stays fixed? This project uses published microarray measurements to identify where that comparison is possible and what changes when the sialic-acid linkage changes instead.

[Live project](https://sam2216.github.io/glycan-selectivity/) · [Assay workbench](https://sam2216.github.io/glycan-selectivity/workbench.html) · [Research brief](docs/research-brief.md) · [Reproduce the analysis](#reproduce) · [Pair audit](results/pair_audit.csv) · [Product hypothesis](docs/product-hypothesis.md)

![Two matched-pair analyses of SNA.V. The α2–6 scores are higher than the corresponding α2–3 scores in every eligible linkage pair.](docs/sna-matched-pairs.png)

## Assay workbench

Load a synthetic example or an authorized assay CSV, check where a Neu5Ac or Neu5Gc control is missing, and download the audit with source line numbers. The workbench matches on run, reagent, condition, scaffold, linkage, spacer and signal unit. It reads user data locally in the tab. [Workbench guide](docs/workbench-guide.md) · [BME pilot plan](docs/product-hypothesis.md)

## N11S docking follow-up

I tested wild-type odorranalectin and N11S against free α-Neu5Gc and α-Neu5Ac on five experimental NMR backbones. The primary docking selectivity shift was near zero (median −0.006 across 15 matched runs). A second scoring function favored N11S more often, so the result depends on the scoring model. The report includes the four score distributions, sensitivity checks, a fucose reference and a direct geometry check of the proposed Ser11 contact.

[Peptide docking results](docs/peptide-docking.md) · [Run or replay the analysis](docking/README.md) · [Raw poses and logs](results/docking/run-files.zip)

## Glycan array results

- **The assay offers few clean identity comparisons.** Of 611 printed glycans, 14 start with a Neu5Gc residue recognized by the matching rule. Eight have an exact Neu5Ac partner. Three pairs meet the primary rule. Three contain a glycan flagged by the source and two carry an additional sialic acid.
- **SNA.V recovers the expected linkage preference.** All 11 unflagged α2–3/α2–6 pairs score higher for α2–6. Ten pairs carry Neu5Ac and one carries Neu5Gc. On the one LacNAc–Sp0 scaffold with both identities in both linkages, the α2–6 minus α2–3 shift is **+9.60 Z-score units for Neu5Ac** and **+6.57 for Neu5Gc**.
- **A local identity difference depends on context.** On α2–6 LacNAc–Sp0, SNA.V scores Neu5Ac at 9.11 and Neu5Gc at 6.07. On the α2–3 version, both scores are near −0.49. MAL.I.V scores Neu5Gc slightly higher on the unfucosylated α2–3 pair (+0.49), then reverses direction on the fucosylated α2–3 pair (−0.23).

These are descriptive array-score contrasts from one panel. Table S5 supplies combined scores without the independent measurements needed to estimate assay-level uncertainty. The three primary pairs provide limited scaffold coverage. Odorranalectin, including the candidate from the original science fair project, was outside this experiment.

## Where this came from

The project grew out of a high-school study that used structure prediction and docking to nominate a peptide candidate for Neu5Gc binding. The follow-up asks what evidence would distinguish Neu5Gc recognition from cross-reactivity with Neu5Ac, linkage preference or the effect of the glycan scaffold. The published odorranalectin study provides an experimental fucose comparator for designing a future peptide assay. [Odorranalectin study](https://doi.org/10.1371/journal.pone.0002381)

## Reproduce

Python 3.9 or newer is sufficient. Run these commands from the repository root.

```sh
python3 -m glycan_selectivity --download
python3 -m unittest discover -s tests -v
```

The first command downloads the archived workbook to `data/table-s5.xlsx`, checks its SHA-256 against the pinned source, and produces the CSVs and standalone `docs/index.html`. After the first download, `python3 -m glycan_selectivity` runs offline. Provide the original file with `--input PATH` if you downloaded it separately.

| Output | Contents |
| --- | --- |
| [pair_audit.csv](results/pair_audit.csv) | All 14 candidates, exact or missing partners, CFG chart IDs, structures, flags and eligibility |
| [paired_scores.csv](results/paired_scores.csv) | Scores and Neu5Gc minus Neu5Ac differences for six selected lectin preparations |
| [linkage_scores.csv](results/linkage_scores.csv) | α2–6 minus α2–3 differences holding identity, scaffold and spacer fixed |
| [sensitivity.csv](results/sensitivity.csv) | Panel sizes, paired medians, ranges and sign counts under three inclusion rules |
| [run.json](results/run.json) | Workbook DOI and digest, pair counts and SNA linkage-control results |

To regenerate the static figure, install Matplotlib 3.9.4 in a virtual environment and run `python3 scripts/plot_results.py`. The analyses and HTML report use the Python standard library.

## Data and reuse

Bojar et al., *A Useful Guide to Lectin Binding*, ACS Chemical Biology (2022), Table S5. The source workbook is distributed by ACS Figshare under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). The tables, figure and dashboard summarize or adapt selected values from that supplement for noncommercial research. The upstream workbook is fetched directly from its archive. A commercial product would require suitable data rights for its inputs. [Paper](https://doi.org/10.1021/acschembio.1c00689) · [Supplement and terms](https://doi.org/10.1021/acschembio.1c00689.s006)

## Research use

The [research brief](docs/research-brief.md) explains the matching and eligibility rules, the limits of these results, and a proposed next study. Use it alongside the [figure](docs/sna-matched-pairs.png) and pair audit when reviewing the project.
