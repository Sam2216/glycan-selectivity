# BME assay review pilot

## First customer and job

Start with a glycomics core or a small biotech assay team comparing a glycan-binding reagent across closely related targets. The buyer is the assay lead. The first user is the analyst who currently reconstructs matched controls across spreadsheets, reagent lots and array designs.

The deliverable is a source-linked audit showing which comparisons are supported, what is missing, and which fields need reconciliation. The [workbench](https://sam2216.github.io/glycan-selectivity/workbench.html) demonstrates this with synthetic inputs and also accepts a normalized CSV. It targets a glycan assay niche where the six measurement-context fields and units have to agree across two identities.

## Design-partner pilot

| Stage | Work | Evidence to collect |
| --- | --- | --- |
| Qualify | Ask an assay lead for one recurring review, their current decision, and an approved normalized export | Existing workflow, review frequency, and analyst time |
| Compare | Have an analyst and the workbench independently audit the same approved tables | Agreement on eligible pairs, missing controls and duplicates, with disagreements adjudicated by an assay scientist |
| Deliver | Return a source-linked CSV and a brief note on which conclusions the data supports | Time to produce the audit, rework, decisions changed, and whether another run would use it |
| Charge | Offer a fixed-scope audit or a repeatable reporting pilot if the comparisons show value | A purchaser willing to pay for a concrete output and return for a second run |

An early benchmark could target exact agreement on an expert-labeled set of known matches and exclusions, a reduction in review time, and zero silent merges when assay conditions differ. Agree on the acceptance criteria with the design partner before reviewing results. The demo has no recorded customers, paid deployments or assay validation.

## Growth path

1. Add import mappings for the first repeated instrument export. Track schema versions and keep raw and normalized fields traceable.
2. Add structure normalization only after collecting an expert-reviewed set of equivalent and misleading labels. If learned matching is useful, rank candidate matches and send uncertain cases for review. Test precision and recall on held-out laboratories or assay panels, with the exact matcher as a baseline.
3. Add deployment controls only when design partners require them. Establish usage agreements, audit-log retention, access control and customer-specific deployment requirements before handling sensitive data.
4. Broaden to a second matched-control assay family only when the workflow and buyer recur.

## Commercial scope

A paid pilot can use customer-authorized or commercially cleared measurements. The separately published Bojar et al. supplement used by the academic benchmark is distributed under CC BY-NC 4.0. Use the synthetic demo for prospective customer walkthroughs. For a sale, license or equity arrangement, confirm the rights you can transfer and get qualified advice on the proposed terms. Buyer interest, recurring use and defensible data access are evidence of business value. [Benchmark data terms](https://doi.org/10.1021/acschembio.1c00689.s006) · [CC license](https://creativecommons.org/licenses/by-nc/4.0/)
