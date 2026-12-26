# A matched-glycan test of Neu5Gc recognition

## Abstract

Neu5Gc and Neu5Ac differ at the N-acyl substituent. A reagent that responds to a Neu5Gc-presenting glycan can also respond to Neu5Ac, the sialic-acid linkage or other features of the printed structure. We reanalyzed a published CFG v5 array using exact terminal-residue swaps that preserved the linkage, the rest of the annotated structure and the spacer. Eight of 14 candidate Neu5Gc glycans had exact Neu5Ac partners, with three eligible for the primary analysis. We also matched α2–3 and α2–6 presentations, holding sialic acid identity fixed. For SNA.V, all 11 eligible linkage swaps favored α2–6. In the one LacNAc–Sp0 context represented at both linkages for both identities, the linkage contrast exceeded the identity contrast. This retrospective pilot identifies gaps in the reference panel and motivates direct measurements of candidate reagent selectivity.

## Background

The original science fair project used docking to nominate an odorranalectin variant for Neu5Gc recognition. The antecedent paper characterizes odorranalectin using L-fucose and reports a disulfide-stabilized NMR structure. Fucose is therefore a reference ligand when testing whether the candidate changes preference. Neu5Gc has also been detected in some normal human tissues, so the presence of Neu5Gc alone cannot establish a tumor-specific marker. [Odorranalectin study](https://doi.org/10.1371/journal.pone.0002381) · [Human incorporation study](https://doi.org/10.1073/pnas.2131556100)

## Methods

**Source and units.** Supplemental Table S5 in Bojar et al. contains 611 CFGv5 structures with printed spacers. The selected columns are SNA.V, MAL.I.V, MAL.I.E, MAL.II.V, LFA and AAL.V. These preparations provide a linkage control, two vendor entries for MAL I, a second Maackia reagent, a broader sialic-acid binding comparator and a fucose-binding comparator. The source combines fluorescence-based Z scores across concentrations using Stouffer’s approach. Each input is one published score for a glycan and reagent preparation. The analysis compares scores within a preparation and does not pool vendor columns. [Primary study](https://doi.org/10.1021/acschembio.1c00689) · [Table S5](https://doi.org/10.1021/acschembio.1c00689.s006)

**Identity contrast.** Locate structures beginning with an explicit Neu5Gc residue in Table S5 notation. Replace only that leading token with Neu5Ac. Require a unique exact string for both members after trimming leading and trailing workbook whitespace. The match therefore retains anomer, linkage, all remaining structure and spacer as encoded. Retain a reason for each exclusion. The primary panel excludes any pair with an additional encoded sialic acid or the source’s pink/red fill on either glycan structure cell. The first sensitivity panel adds unflagged pairs with additional sialic acid. The second includes all exact pairs. Each complete score pair contributes ΔZ = Z(Neu5Gc) − Z(Neu5Ac).

**Linkage contrast.** Within each identity, look for single-sialic-acid structures that start with an α2–3 link and have a unique α2–6 match after changing only the first linkage. Keep 17 exact linkage matches in the audit. The descriptive linkage control uses the 11 where neither member was source-flagged. Scores are reported as α2–6 minus α2–3. The four glycans in the shared LacNAc–Sp0 comparison are CFG 260 and 269 for Neu5Ac, and CFG 284 and 287 for Neu5Gc.

**Interpretation.** This is a retrospective analysis. The fixed inclusion rules make the result reproducible. They do not make the analyses prospective. The median and range summarize the printed panel. The pair counts are structural comparisons with related scaffolds, so no p-values or replicate-based confidence intervals are reported.

## What the results support

- SNA.V favors α2–6 in this array across all 11 unflagged linkage comparisons. On LacNAc–Sp0, the direction holds for both identities. The strength of that conclusion outside this array depends on scaffold coverage and presentation.
- Only one unflagged Neu5Gc α2–3/α2–6 comparison is represented. That limits the Neu5Gc-specific generalization despite the broader linkage control.
- Comparison of the six preparations shows how a single summary can obscure local behavior. For example, the MAL.I.V primary median is +0.027 Z units. Its median is −0.074 when the two additional-sialic-acid pairs are added. In the primary panel its largest positive shift is +0.491 for the unfucosylated α2–3 pair.
- The strict matcher may miss equivalent structures described with reordered branches or different encodings. It can establish what stayed fixed in the workbook label. Spot density, surface accessibility, saturation and assay conditions remain potential influences. Cross-platform work has documented sensitivity to how glycans are presented. [Cross-platform study](https://doi.org/10.1093/glycob/cwu019)

## Proposed mentored follow-up

**Question.** How much does the candidate’s preference for Neu5Gc over Neu5Ac change relative to wild-type odorranalectin, and how stable is the change across matched contexts?

1. Fix a panel and analysis before inspecting candidate results. The minimal informative design crosses Neu5Ac/Neu5Gc and α2–3/α2–6 for a shared scaffold. Include a second scaffold if available, plus desialylated scaffold, fucose, spacer and blank comparators. Keep the reference reagent and candidate identifiers explicit.
2. Ask the collaborating lab to select a quantitative binding assay and a separate confirmation format. Agree on the reference reagents, replicate definition, detection limits, criteria for interpretable signals and how to report measurements outside the quantifiable range. Keep independent runs distinct from technical spots.
3. For a validated concentration-response readout, predefine a selectivity contrast on an appropriate scale within each context and then compare that contrast between the candidate and wild type. Report uncertainty across independent runs and retain both an identity profile and a scaffold/linkage profile. If dissociation constants can be estimated reliably, a positive difference in log(KD of Ac / KD of Gc) would indicate a relative shift toward Neu5Gc.
4. Establish in a small pilot whether positive and negative controls separate and curves support the intended fit. Use assay variability and a mentor-agreed minimum meaningful effect to plan confirmation. Treat invalid controls or unidentifiable curves as inconclusive. For a possible paper, evaluate whether an independent panel, a directly validated reagent, or evidence comparing assay formats makes a distinct contribution.

The benchmark, workbook citation and audit can go into a methods supplement. A future manuscript would need a clearly defined contribution and evidence from the follow-up study. The current analysis does not measure peptide affinity or clinical performance.
