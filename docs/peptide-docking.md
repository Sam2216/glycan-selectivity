# N11S versus wild-type odorranalectin

## Result

**The primary docking analysis did not reproduce a consistent increase in Neu5Gc selectivity for N11S.** Across 15 complete WT/N11S × Neu5Ac/Neu5Gc comparisons, the median mutation-associated selectivity shift was −0.006 Vina score units. Four shifts were positive, eight negative and three zero at the precision of the output. No NMR model had a positive median across its three seeds. The range (−0.583 to +0.664) describes variation across model–seed combinations. A deeper search on three models also gave a near-zero median shift (−0.012). The study completed 217 docking jobs, including 25 wild-type fucose controls.

The comparison addresses the science fair hypothesis with an experimental WT backbone ensemble and matched ligand inputs. The original project used predicted peptide structures. The current mutant structures retain the WT backbone, so this study cannot test an N11S-induced backbone rearrangement.

![Primary score distributions and paired selectivity shifts under five docking protocols](peptide-docking.png)

## The four primary conditions

| Peptide | α-Neu5Ac median | α-Neu5Gc median |
| --- | ---: | ---: |
| WT | −3.234 | −3.016 |
| N11S | −3.157 | −3.001 |

These are medians of the top docking scores in each condition. Lower values score better. The selectivity result is calculated within each matched model and seed before taking the median. Subtracting the four marginal medians would discard the pairing.

For each peptide, define Neu5Gc preference as **score(Neu5Ac) − score(Neu5Gc)**. The mutation’s selectivity shift is the N11S value minus the WT value. A positive shift means the mutation favored Neu5Gc relative to Neu5Ac in that comparison.

**Worked example.** For NMR model 1 and seed 104729, WT gives −3.674 − (−3.192) = −0.482. N11S gives −3.055 − (−3.080) = +0.025. Subtracting gives a +0.507 selectivity shift. The absolute score got worse for both sugars in this run, with a greater loss for Neu5Ac. Paired contrasts expose that distinction.

## Sensitivity and controls

| Changed assumption | Matched comparisons | Median shift | Range | Positive / zero / negative |
| --- | ---: | ---: | ---: | ---: |
| Primary Vina | 15 | −0.006 | −0.583 to +0.664 | 4 / 3 / 8 |
| Vinardo scoring | 10 | +0.055 | −0.046 to +2.030 | 9 / 0 / 1 |
| Whole-peptide search box | 10 | 0.000 | −0.544 to +0.570 | 3 / 4 / 3 |
| Alternate Ser11 orientation | 10 | +0.051 | −0.444 to +0.792 | 5 / 1 / 4 |
| Deeper primary-style search | 3 | −0.012 | −0.366 to +0.007 | 1 / 0 / 2 |

**Scoring sensitivity.** On the ten model–seed blocks shared across the first four protocols, the primary Vina median is 0.000. Vinardo tends to favor N11S, with a small median increase and a much larger shift in model 5 at seed 104729 (+2.030). This is a model-dependent signal. Vina and Vinardo use related empirical scoring functions, and there is no measured affinity benchmark here for choosing between them. [Vina](https://doi.org/10.1021/acs.jcim.1c00203) · [Vinardo](https://doi.org/10.1371/journal.pone.0155183)

**Search depth.** The default evaluation budget was used for a fresh run on each of three shared model–seed blocks, with no carryover of poses from the capped runs. One positive contrast flipped negative and the two rounded-zero contrasts became small shifts in opposite directions. This check covers three models and one seed per model.

**Fucose reference.** L-fucose is a published WT ligand. In primary docking, 14 of 15 top fucose poses contacted at least one experimentally implicated residue within 4 Å, and 11 contacted at least two. Vinardo produced 9 of 10 and 6 of 10, respectively. The primary search was centered on these residues, so this checks consistency within the designated region. 2JQW is an apo structure and gives no bound fucose coordinates for pose validation. [Original odorranalectin study](https://doi.org/10.1371/journal.pone.0002381) · [PDB 2JQW](https://www.rcsb.org/structure/2JQW)

**Proposed Ser11 contact.** For the 15 primary N11S–Neu5Gc top poses, the added Neu5Gc hydroxyl oxygen was 12.16–18.64 Å from the Ser11 side-chain oxygen (median 14.71 Å). None approached within 3.5 Å. This checks the specific hypothesis that Ser11 contacts the extra hydroxyl that distinguishes Neu5Gc. The whole-peptide sensitivity run also showed no N11S top poses with the extra hydroxyl within 3.5 Å. Other interactions or a different peptide conformation remain possible.

## Limits and the decision for a follow-up

The inputs are rigid apo structures, with two static N11S side-chain orientations tested, and isolated α-monosaccharides. The alternate rotamer in model 1 has a 2.27 Å nearest nonlocal heavy-atom approach, and the mutant models were not energy-minimized. The protocol omits explicit solvent and glycans attached to a scaffold. The ligands also have different prepared torsion counts (12 for Neu5Gc and 10 for Neu5Ac). A score difference includes how the model handles those differences. The runs assess sensitivity to the computational setup. They provide no experimental confidence interval or affinity estimate. A small median docking contrast does not establish equivalent binding. Default Vina scoring also ignores the supplied atomic partial charges, an important limitation when interpreting contacts involving charged sugars. [Vina documentation](https://autodock-vina.readthedocs.io/en/latest/faq.html)

The most direct follow-up would compare WT and N11S in a quantitative binding assay with paired Neu5Ac and Neu5Gc presentations. Include both α2–3 and α2–6 on a common scaffold and retain fucose as a reference. The initial [array benchmark](research-brief.md) explains why holding scaffold and spacer fixed matters. Agreement across a second presentation format would make the linkage and identity effects easier to interpret.

## Reproduce or audit

A second preparation run regenerated all prepared input files byte for byte on the same environment. An independent rerun of the four model-1, seed-104729 primary jobs regenerated all four pose files byte for byte. The GitHub workflow recalculates the analysis tables from the archived poses. The workflow does not rerun the docking engine.

- [Step-by-step protocol, commands and PyMOL walkthrough](../docking/README.md)
- [Paired contrasts](../results/docking/paired_contrasts.csv) and [sensitivity table](../results/docking/sensitivity.csv)
- [Per-job scores and geometry](../results/docking/jobs.csv) and [fucose controls](../results/docking/fucose_controls.csv)
- [Prepared structures, all saved poses and logs](../results/docking/run-files.zip) and [input provenance](../results/docking/metadata.json)
