# Docking protocol for wild-type odorranalectin and N11S

## Question and sign convention

Does N11S change the docking preference for Neu5Gc relative to Neu5Ac compared with wild-type odorranalectin? Both ligands must be docked to each version of the peptide. A better N11S score for Neu5Gc alone does not answer the selectivity question.

For each matched model and random seed, calculate `D = score(Neu5Ac) − score(Neu5Gc)` for each peptide. Then calculate `ΔΔ = D(N11S) − D(WT)`. Positive ΔΔ indicates a stronger modeled preference for Neu5Gc with N11S. Scores come from the selected docking function. They are not measured binding free energies and cannot be converted into dissociation constants.

## Design

- **Receptor.** PDB 2JQW is the 20-model solution NMR structure of wild-type odorranalectin. Use model numbers 1, 5, 9, 13 and 17 fixed by index. Starting coordinates and terminal atoms match within each peptide pair. Verify the sequence, the Cys6–Cys16 sulfur distance and bonded cysteine templates. Use a rigid receptor with free termini. [PDB 2JQW](https://www.rcsb.org/structure/2JQW) · [Original study](https://doi.org/10.1371/journal.pone.0002381)
- **Mutation.** Preserve the backbone and Cβ, remove Asn OD1 and ND2, and place the Ser Oγ along the original Cβ–Cγ direction at 1.41 Å. In the rotamer sensitivity run, consider rotations of −120° and +120° about Cα–Cβ and choose the one giving the larger minimum distance from Oγ to non-residue-11 heavy atoms. Both are static hypotheses. The preparation does not relax the backbone or sample a solution ensemble for N11S.
- **Ligands.** Use the CCD ideal coordinates for α-Neu5Ac (SIA), α-Neu5Gc (NGC) and α-L-fucose (FUC). Set the sialic-acid carboxylates to charge −1 and fucose to charge 0, add explicit hydrogens and prepare the ligands with Meeko. These are free monosaccharides with one fixed starting ring structure each. [SIA](https://www.rcsb.org/ligand/SIA) · [NGC](https://www.rcsb.org/ligand/NGC) · [FUC](https://www.rcsb.org/ligand/FUC)
- **Primary docking.** Vina score, a 20 Å cube centered on the average Cα position of WT residues K5, C6, F7, C16 and T17 for each model, and seeds 104729, 130363 and 155921. Apply identical centers and box sizes to both peptides for each model. Use exhaustiveness 12, a maximum of 3,500 score evaluations per search trajectory, and save up to five poses per job. The capped design was fixed before collecting results so the full matrix could run locally.
- **Sensitivity checks.** Change one factor at a time to Vinardo scoring, a whole-peptide box, or the alternative N11S orientation. Use the first two seeds for each sensitivity condition and compare to the same two seeds in the primary matrix where applicable. For search-depth sensitivity, rerun models 1, 9 and 17 with seed 104729 and Vina’s default evaluation budget. Vinardo and Vina share parts of the docking framework, so this is a test of model sensitivity.
- **Reference ligand.** Dock FUC to WT with both scoring functions in the site box. Inspect whether the top pose approaches published fucose-site residues within 4 Å heavy-atom distance. This is a qualitative site check. 2JQW is the apo structure and supplies no experimental fucose pose for RMSD redocking.
- **Summaries.** Compare paired top-score differences by seed and model. Report ranges and sign counts. Seeds measure search variability, while members of one NMR ensemble share the same underlying measurements. Neither provides independent experimental replicates.

## Read the files in order

1. Start with the four score columns in `paired_contrasts.csv`. Each row matches the peptide backbone, search seed and protocol across both ligands and both peptides.
2. Compare `gc_improvement` with `ac_improvement`. Both express WT minus mutant score. Their difference is `delta_delta`, the mutation’s selectivity shift.
3. Use `sensitivity.csv` to see whether a changed scoring function, wider search box, second serine orientation or longer search changes the conclusion. Use the full CSV to compare only the shared model–seed combinations. Look at the sign counts and ranges as well as the medians.
4. Check `fucose_controls.csv` for the reference-site behavior and `jobs.csv` for pose counts, scores, distances and contacts. `res11_polar_to_gc_glycolyl_o_a` measures the distance from the extra hydroxyl oxygen on Neu5Gc to the closest residue-11 side-chain polar heavy atom in each top pose. A distance is a geometry check, with no directional hydrogen-bond criterion.
5. Inspect a paired pose if a result stands out. In PyMOL, load the extracted receptor PDB and the matching ligand PDBQT. Use the same model and seed for the WT comparison.

```text
load data/docking-replay/prepared/m1-N11S.pdb, n11s
load data/docking-replay/runs/primary__m1__s104729__N11S__NGC.pdbqt, neu5gc
show sticks, n11s and resi 5+6+7+11+16+17
show sticks, neu5gc
zoom neu5gc, 10
```

## Run it

Run from the repository root on a machine with AutoDock Vina 1.2.7. Preparation was verified with Intel CPython 3.10.15 on macOS under Rosetta, and docking used the native ARM64 Vina executable. With the same package pins, native macOS ARM64 Python 3.12 failed in Meeko hydrogen placement. For that setup, the archived prepared inputs provide a direct route to rerunning docking. The Vina installation page links to platform binaries. [Vina installation](https://autodock-vina.readthedocs.io/en/stable/installation.html)

```sh
python3.10 -m venv .venv
source .venv/bin/activate
python -m pip install -r docking/requirements.txt
vina --version
python -m docking.prepare
python -m docking.run --workers 6
python -m docking.summarize
```

Use `--vina /path/to/vina` if the executable is outside PATH. Use `--workers 2` on a small machine. Decrease the worker count if necessary. Each individual job uses one CPU. The prepared PDB and PDBQT files, job logs and raw pose outputs are written under `data/peptide-docking`. The result summary is written under `results/docking`. The workbook benchmark in the main README runs independently.

To rerun docking from the exact receptor and ligand inputs used here, or to verify the published contrasts directly from the saved poses, use an empty work directory.

```sh
mkdir -p data/docking-replay
unzip results/docking/run-files.zip -d data/docking-replay
python -m docking.summarize --work data/docking-replay --out data/replayed-summary
diff -u results/docking/paired_contrasts.csv data/replayed-summary/paired_contrasts.csv
python -m docking.run --work data/docking-replay --workers 6
```

The first three commands through the diff use Python’s standard library and the system unzip tool. Re-docking requires Vina. Compare rounded scores and pose metadata with awareness of platform-specific numeric differences. Use `results/docking/metadata.json` to verify the archive checksum.

## Software references

- [AutoDock Vina 1.2](https://doi.org/10.1021/acs.jcim.1c00203)
- [Vinardo scoring](https://doi.org/10.1371/journal.pone.0155183)
- [Meeko preparation documentation](https://meeko.readthedocs.io/en/latest/)
