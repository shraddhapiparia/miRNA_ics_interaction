# miRNA × ICS Interaction Analysis in Pediatric Asthma

An end-to-end R pharmacogenomics workflow investigating whether circulating
microRNA (miRNA) expression modifies the association between inhaled
corticosteroid (ICS) use and asthma exacerbation risk in children.

The study combines cross-cohort interaction modeling, fixed-effect meta-analysis,
cis-miR-QTL mapping, mediation analysis, and pathway characterization to
prioritize candidate biomarkers and generate mechanistic hypotheses.

## Key findings

- **miR-584-5p:** Higher expression was associated with greater exacerbation
  risk among ICS-treated children, with a weaker or absent association among
  non-ICS children. The CAMP ordinal-outcome sensitivity analysis showed a
  directionally consistent, nominal interaction (OR = 1.70; Wald p = 0.048).
- **miR-205-5p:** Showed a different treatment-stratified association pattern,
  with greater risk associated with higher expression primarily among
  non-ICS children. This pattern should not be interpreted as evidence of
  corticosteroid resistance.
- **Biological follow-up:** cis-miR-QTL analysis identified genetic associations
  with miR-584-5p expression, including rs36047. Target and pathway analyses
  implicated glucocorticoid-response, inflammatory, and airway-related
  signaling pathways.

The miRNA interaction signals were nominal rather than significant after
screen-wide false discovery rate (FDR) correction. These are **candidate**
biomarkers requiring further validation, not established predictors of treatment
benefit. The estimated mediation indirect effect was not statistically
significant.


## Quick start: synthetic demonstration

Run a data-independent example of the central statistical approach using only
base R. No cohort files, package installation, or internet access are required
once R is installed.

```bash
Rscript --vanilla examples/synthetic_demo.R
Rscript --vanilla tests/test_synthetic_demo.R
Rscript --vanilla run_all.R --check
```

The example simulates two independent cohorts with an intentionally positive
miRNA × ICS log-odds interaction, fits adjusted logistic regression models,
combines the interaction estimates with fixed-effect inverse-variance weighting,
and produces treatment-stratified predicted probability curves.

Outputs (by default under `results/synthetic_demo/`):

- `interaction_estimates.csv` — coefficients, standard errors, odds ratios,
  Wald 95% confidence intervals, and p-values.
- `predicted_probabilities.pdf` — model-based probability curves for the
  two synthetic cohorts.

To use a different output directory:

```bash
Rscript --vanilla examples/synthetic_demo.R /tmp/mirna-demo
```

The tests check the simulated interaction, coefficient extraction, effect-size
calculations, meta-analysis, and expected output files. This example is a
methodological demonstration, **not a replay of the study or validation of
the biological findings or all production scripts**.

## Study design

| Dataset | Role | Outcomes |
| --- | --- | --- |
| CAMP (Childhood Asthma Management Program) | Discovery | Emergency department visits/hospitalizations (EDHOS); binary and ordinal models |
| GACRS (Genetics of Asthma in Costa Rica Study; CRA in the code) | Replication | Asthma hospitalizations and emergency visits |
| CAMP_NEW | Additional CAMP sequencing dataset evaluated by the current analysis script | EDHOS using the dataset-specific outcome definition |

The discovery and GACRS replication outcomes are related but do not have
identical definitions. The additional CAMP dataset is described separately;
its analysis should not be taken to establish participant independence.

## Analytical workflow

```mermaid
flowchart TD
    A["miRNA counts + phenotype data"] --> B["Filtering, sample matching and normalization"]
    B --> C["Cohort-specific logistic interaction models"]
    C --> D["Candidate replication and stratified associations"]
    D --> E["Fixed-effect inverse-variance meta-analysis"]
    D --> F["Ordinal outcome sensitivity analysis in CAMP"]
    E --> G["Candidate biological characterization"]
    G --> H["cis-miR-QTL"]
    G --> I["miRNA targets and pathway analysis"]
    H --> J["Exploratory mediation analysis"]
```

### Expression preprocessing and quality control

MiRNA counts are filtered and matched to available phenotype data.
The current primary interaction script applies quantile normalization and
log2 transformation. Earlier normalization comparisons evaluated log-transformed
raw counts, TMM (edgeR), DESeq2 median-of-ratios, and quantile normalization,
using expression density, PCA, relative log expression (RLE), mean–SD trends,
and cross-method correlations.

![Cross-method expression density comparison](results/qc/merged_density_plot.png)

![Mean–SD trends by normalization method](results/qc/merged_mean_sd.png)

*Existing QC figures illustrate cross-sample distribution alignment and
reduced mean–SD dependence under quantile normalization.*

### Interaction modeling and replication

For each miRNA, the primary analysis fits an adjusted logistic regression:

```text
logit(P(exacerbation)) = intercept + miRNA + ICS + miRNA:ICS + covariates
```

The interaction coefficient quantifies how the miRNA–outcome log-odds
association differs by ICS status; its exponential is the interaction odds
ratio (the ratio of miRNA odds ratios). Covariates are cohort-specific.
The analysis includes:

- Candidate discovery in CAMP and replication in GACRS.
- Treatment-stratified association estimates and predicted probabilities.
- Multiple-testing correction using the Benjamini–Hochberg FDR.
- Proportional-odds sensitivity models in CAMP.
- Fixed-effect inverse-variance meta-analysis on the log-odds scale.

### Biological characterization

- **cis-miR-QTL:** Test SNP associations with miR-584-5p expression,
  adjusting for covariates and ancestry principal components; examine linkage
  disequilibrium and follow-up associations.
- **Target and pathway analyses:** Evaluate experimentally supported miRNA
  targets and pathway context, including glucocorticoid-response and related
  signaling pathways.
- **Exploratory mediation:** Evaluate the hypothesized SNP → miRNA →
  exacerbation pathway, including treatment-stratified analysis. The estimated
  indirect effect was not statistically significant; this analysis does not
  establish mediation or causality.

## Limitations

- **Multiple testing and uncertainty:** The candidate interaction signals
  did not survive screen-wide FDR correction; marginal evidence and effect
  uncertainty warrant further independent validation.
- **Cohort and outcome heterogeneity:** Differences in cohort composition,
  endpoint definitions, treatment context, and sample size limit comparability
  and generalizability.
- **Confounding and selection:** ICS use may reflect underlying disease
  severity (confounding by indication), particularly in observational settings.
  Residual confounding, selection and complete-case analyses may bias estimates.
- **Measurement and technical factors:** Timing of miRNA measurement relative
  to treatment and exacerbations matters; unmeasured sequencing or batch
  effects cannot be excluded.
- **Mechanistic interpretation:** Statistical interactions, genetic associations,
  and database-derived target enrichment generate hypotheses. Nonsignificant
  mediation and the absence of tissue-specific functional confirmation preclude
  causal or clinical claims.

## Repository structure

| Path | Purpose |
| --- | --- |
| [analysis/00_mirna_gPCA_batch_qc.R](analysis/00_mirna_gPCA_batch_qc.R) | Optional batch-effect QC when appropriate batch metadata are available |
| [analysis/01_mirna_ics_interaction_modeling_and_replication.R](analysis/01_mirna_ics_interaction_modeling_and_replication.R) | Main interaction scans, replication, sensitivity models and meta-analysis |
| [analysis/02_mirna_cis_miR_QTL.R](analysis/02_mirna_cis_miR_QTL.R) | cis-miR-QTL and genetic follow-up |
| [analysis/03_miR_gene_enrichment_pathways.R](analysis/03_miR_gene_enrichment_pathways.R) | miRNA target and pathway analysis |
| [analysis/04_mediation_rs36047_miR584.R](analysis/04_mediation_rs36047_miR584.R) | Exploratory mediation and SNP-related models |
| [run_all.R](run_all.R) | Entry point for the main restricted-data workflow |
| [renv.lock](renv.lock) and [sessionInfo.txt](sessionInfo.txt) | Recorded package versions and R session |
| [scripts/sesion_info.R](scripts/sesion_info.R) | Session-information helper (existing filename) |
| [examples/](examples/) and [tests/](tests/) | Standalone synthetic example and automated checks |
| [results/](results/) | Selected study figures and generated outputs |

## Reproducing the full research analysis

The original study environment records **R 4.5.2** and **Bioconductor 3.22**.
The main analysis requires approved access to cohort data and may also require
database resources and system libraries. Use the recorded environment rather
than substituting the synthetic example for the study inputs.

From the repository root, with authorized input data staged and any additional
script-specific resources available:

```bash
Rscript --vanilla run_all.R --check
Rscript -e 'if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv", repos = "https://cloud.r-project.org"); renv::restore(prompt = FALSE)'
Rscript -e 'renv::load(); source("run_all.R")'
Rscript scripts/sesion_info.R
```

The workflow expects restricted input directories `data/CAMP`, `data/CRA`,
and `data/CAMP_NEW`. Exact filenames and schema expectations are specified
in the individual analysis scripts. Batch QC is a separate optional step
requiring suitable metadata.

The GitHub Actions workflow runs the synthetic demonstration, tests, and
data-independent entry-point checks; it does not execute the protected-data
research workflow.

## Data availability

Raw clinical, genotypic, and miRNA sequencing data are not included because
of cohort data-use agreements and patient privacy restrictions. The synthetic
demonstration creates artificial records and uses no information about actual
participants.

## License and research attribution

Code is provided under the [MIT License](LICENSE). See the associated
[research abstract](https://academic.oup.com/ajrccm/article-abstract/211/Supplement_1/A5441/8336421)
for study context. Full paper under submission.
