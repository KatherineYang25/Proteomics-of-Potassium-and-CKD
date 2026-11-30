# Plasma Proteomics of Dietary Potassium and Chronic Kidney Disease

R analysis code from my first-authored study of dietary potassium, circulating proteins, and incident chronic kidney disease (CKD) in the **Atherosclerosis Risk in Communities (ARIC) Study**. The project combines high-dimensional proteomics, internal discovery and replication, survival analysis, elastic net modeling, and scientific visualization.

**Researcher:** Jiaqi (Katherine) Yang, Johns Hopkins Bloomberg School of Public Health. I contributed to the formal statistical analysis and wrote the original manuscript draft, working with the study team.

## Related publication

Yang J, Bernard L, Chen J, Sullivan VK, Yu B, Rhee EP, Welling PA, Rebholz CM. **Plasma Proteomic Profile of Dietary Potassium and Incident CKD.** *Clinical Journal of the American Society of Nephrology.* 2026;21(1):61–71.

[Published article](https://doi.org/10.2215/CJN.0000000864) · [Open-access full text, figures, and supplementary materials](https://pmc.ncbi.nlm.nih.gov/articles/PMC12453620/)

## Research question

Which circulating proteins are associated with dietary potassium intake, and how do those proteins relate to subsequent CKD risk?

The published study analyzed **4,955 SomaScan aptamer measurements** in **10,194 ARIC participants**, with separate discovery and replication samples. It linked dietary exposure and molecular measurements to longitudinal kidney outcomes. The article provides the final study definitions, estimates, and biological interpretation.

## Analysis guide

The repository contains one research script, [`Omics of potassium 20241014 code.R`](Omics%20of%20potassium%2020241014%20code.R), organized into the following analysis components:

| Component | What the code covers |
| --- | --- |
| [Data preparation and descriptive analysis](Omics%20of%20potassium%2020241014%20code.R#L57) | Protein annotations, prepared discovery/replication datasets, covariate derivations, standardized potassium measures, kidney-outcome merges, and summary tables. |
| [Protein discovery and replication](Omics%20of%20potassium%2020241014%20code.R#L266) | Multivariable linear regression, false discovery rate correction, and assessment of potassium–protein associations in the replication sample. |
| [Survival and subgroup analyses](Omics%20of%20potassium%2020241014%20code.R#L765) | Cox proportional hazards models, kidney outcomes, interaction tests, subgroup estimates, and sensitivity analyses. |
| [Mediation analysis](Omics%20of%20potassium%2020241014%20code.R#L1314) | Linear mediator models and probit outcome models using the `mediation` package to examine candidate protein-mediated associations. |
| [Elastic net and prediction](Omics%20of%20potassium%2020241014%20code.R#L1419) | Penalized Cox models, cross-validation, protein-selection frequencies, and C-statistic comparisons. |
| [Protein signatures](Omics%20of%20potassium%2020241014%20code.R#L1877) | Weighted protein scores and their associations with incident CKD. |

Visualization sections include [volcano plots and discovery–replication comparisons](Omics%20of%20potassium%2020241014%20code.R#L565), [protein-correlation heatmaps](Omics%20of%20potassium%2020241014%20code.R#L1235), and [plots comparing potassium–protein associations with CKD hazard ratios](Omics%20of%20potassium%2020241014%20code.R#L1375).

## Data access and execution

Individual-level ARIC clinical and proteomic data are **controlled-access and are not included**. Access requests are handled through the ARIC Study Coordinating Center or NHLBI BioLINCC, as described in the publication's data availability statement.

The script starts from prepared analysis tables rather than raw assay files. Its initial inputs are:

- `soma_visit_3_annot_ANML_SMP_updated.txt`: protein annotations and filtering flags.
- `soma_v3_SMP.csv`: the prepared analysis dataset.
- `soma_v3_SMP_d.csv` and `soma_v3_SMP_v.csv`: prepared discovery and replication datasets.
- `kidney_outcomes_separated.dta`: kidney outcomes and follow-up information.

Packages are declared through the `library()` calls at the start of the script. They include `survival`, `glmnet`, `mediation`, `ggplot2`, `ggrepel`, `data.table`, `dplyr`, and `readstata13`, among others.

Execution requires the original project setup: `soma.dir`, `in.dir`, `ckd.dir`, and `out.dir`, the corresponding input files, and the output subfolders referenced in the code. These directory variables are not defined in this repository. The first line clears the R workspace, so initialization must precede defining those paths and running the data-preparation sections.

Some analysis and plotting blocks also read saved model results from earlier analyses. The script retains the original research organization; running every section consecutively from a fresh clone requires those inputs and intermediate results. It can be reviewed independently of access to the study data.
