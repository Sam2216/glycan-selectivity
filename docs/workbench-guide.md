# Assay workbench

[Open the workbench](https://sam2216.github.io/glycan-selectivity/workbench.html)

The workbench checks whether a normalized table has enough matched observations to compare Neu5Ac with Neu5Gc. It calculates descriptive signal differences within exact contexts. Assay interpretation and the suitability of the supplied identifiers remain with the analyst.

## Run a review

1. Open the workbench and select **Load synthetic demo**. Thirteen fictional observations yield four matched groups, two groups missing one identity, and one group with duplicate observations.
2. Download the CSV template. Fill it with de-identified measurements you are authorized to use. Prepare one row per identity and condition, and download or retain the original export separately.
3. Upload the CSV. Filter the results to missing controls or duplicates and trace each decision to a physical line number. The header is normally line 1.
4. Use **Export audit** to download all groups, including entries hidden by the filter. Save alongside the source CSV. Choose **Clear data** to remove the current audit from the page.

All input rows are validated before results are calculated. A malformed cell stops the import and identifies the first problem. Quoted commas and doubled quotes are supported. The live demo loads a published synthetic CSV from this site. User CSV contents are read locally and held in tab memory. The workbench requires no sign-in and uses no upload endpoint, analytics scripts or persistent browser storage. Avoid clinical and patient data.

## CSV fields

| Column | Definition |
| --- | --- |
| `run_id` | An independent assay acquisition or batch key. Distinct runs remain distinct. |
| `reagent` | Reagent identifier, including preparation or lot if relevant. |
| `condition` | A consistent label covering concentration, protocol and any other conditions you need to hold fixed. |
| `scaffold` | The shared glycan structure with the varied terminal residue excluded. Use the same verified label for both identities. |
| `linkage` | Explicit terminal sialic-acid linkage, for example `a2-3`. |
| `spacer` | The array spacer or an explicit label for no spacer. |
| `unit` | Identical response scale and units for each comparison. |
| `identity` | `Neu5Ac` or `Neu5Gc`. |
| `signal` | A finite number in the declared unit. The workbench preserves negative values. |

The first seven fields form the matching key. Matching trims surrounding whitespace and otherwise uses exact labels. It does not infer chemical equivalence, standardize units, or fill missing metadata. Each context must contain exactly one observation for each identity. Duplicate observations take precedence over missing-control labels to flag ambiguity. Aggregate technical spots upstream using an assay-specific rule, or keep them in separate context labels when appropriately paired. Two runs with equivalent structures may still yield different results, so the audit preserves every run instead of pooling them.

For a matched context, the output difference is **signal(Neu5Gc) − signal(Neu5Ac)** in the input unit. A large difference can be affected by readout scale, background, saturation, and measurement uncertainty. The workbench does not calculate affinity, significance, or clinical predictions.

## Verify locally

Run the following commands at the repository root.

```sh
node --test tests/audit.test.js
python3 -m http.server 8000 --directory docs
```

Visit `http://localhost:8000/workbench.html`. The comparison engine and UI use browser-native JavaScript and have no package dependencies. The original Python glycan-array pipeline and docking archive replay run independently.

## Use for a pilot

Give a prospective team the workbench, a mapping for its export fields, and a written acceptance test. Ask its assay scientist to review matches against an agreed source sheet. Record time spent preparing the file, false matches, missed pairs, and whether the audit changed a control decision. Data supplied by the team requires its authorization. Use the synthetic example for a portable demonstration. The published Bojar et al. benchmark is a separately attributed, noncommercial research input. [Product hypothesis](product-hypothesis.md)
