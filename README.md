# KPNA2 in hepatocellular carcinoma

**Does higher KPNA2 expression in liver tumours translate into a reliable signal for patient survival?** This study examines that question across TCGA-LIHC and six GEO series. It integrates gene expression, copy number, DNA methylation and somatic mutations with immune profiling and survival analysis. A separate computational screen examines compounds targeting KPNA2, AURKB and EZH2.

[**Read the full scientific discussion**](DISCUSSION.md) · [Objectives](DISCUSSION.md#study-objectives) · [Hypotheses and findings](DISCUSSION.md#hypotheses-and-main-findings) · [Research priorities](DISCUSSION.md#research-priorities)

[Supplementary information S1–S12](supplementary/) · [Summary PDF](supplementary/HCC_KPNA2_S1-S12.pdf) · [Study inputs](inputs_public/inventory.tsv) · [Survival results](#6-external-overall-survival-results) · [Model coefficients](frozen_validation/tables/frozen_coefficients.tsv) · [Reproduce the analysis](#restore-and-check-files)

**For reviewers.** The [supplementary file register](supplementary/File_register.csv) indexes 360 supporting files. See the [download guide](supplementary/#download-the-files) for individual supplements or the complete archive.

**Main finding.** KPNA2 expression was higher in tumours in all three discovery series and tracked cell-cycle activity. Neither KPNA2 alone nor the full ten-gene score showed conclusive prognostic performance in the external cohorts.

## Objectives and hypotheses

We asked whether higher tumour KPNA2 expression is reproducible, which molecular programmes accompany it, and whether the signal helps predict survival among patients with hepatocellular carcinoma (HCC). We also assessed immune composition and the evidence for pursuing computationally screened compounds.

| Hypothesis | What we observed | Where to look |
|---|---|---|
| Higher KPNA2 expression recurs across tumour cohorts. | The direction agreed across all three series. Statistical significance depended on the meta-analysis method. | [Expression and pooling](#2-geo-expression-results) |
| KPNA2 tracks a proliferative phenotype. | E2F and G2–M associations persisted after removing KPNA2 from the gene sets. | [Pathways](#8-functional-enrichment) and [sensitivity checks](#13-additional-statistical-checks) |
| A KPNA2-containing score predicts survival across platforms. | Both complete-panel hazard ratio intervals included 1. The association in GSE14520 applies to a reduced panel. | [External assessment](#6-external-overall-survival-results) |
| Docking identifies candidates for further testing. | The leading poses passed geometry checks, but predicted properties raised concerns about solubility and exposure. | [Docking](#11-virtual-screening-and-docking) and [ADMET](#12-admet-predictions) |

**Results by supplementary file**  [S1](#1-cohorts-and-data-sources) · [S2](#2-geo-expression-results) · [S3](#3-meta-analysis-and-sensitivity) · [S4](#4-molecular-and-protein-findings) · [S5](#5-tcga-survival-and-model-development) · [S6](#6-external-overall-survival-results) · [S7](#7-string-and-regulatory-networks) · [S8](#8-functional-enrichment) · [S9](#9-immune-expression-signatures) · [S10](#10-cibersort-and-timer2) · [S11](#11-virtual-screening-and-docking) · [S12](#12-admet-predictions) · [S13](#13-additional-statistical-checks)

Sections 1–12 follow the [published supplement order](supplementary/). Section 13 reports additional manuscript analyses directly below. The **ten-gene score** is the model assessed for external survival. The **23-gene score** appears in separate network and immune analyses.

## 1. Cohorts and data sources

| TCGA-LIHC data layer | Patients or records | Analysis population |
|---|---:|---|
| Clinical records | 377 | Genomic Data Commons cases |
| Tumour expression | 371 | Primary tumours with normalized measurements |
| Copy number | 370 | GISTIC calls |
| Methylation | 377 | Gene-level measurements |
| Matched multi-omics | 364 | Clinical data and all three molecular assays |
| Somatic variants | 358 | Patients represented in the mutation file |
| Overall survival | 304 | Matched expression, known outcome and positive follow-up |
| Deaths | 130 | 42.8% of the survival cohort |

These populations overlap. Median follow-up was 28.9 months and median overall survival was 45.5 months. We used GSE84402, GSE101685 and GSE62232 for expression discovery and three different GEO series for external survival assessment.

[Input inventory](inputs_public/inventory.tsv) · [TCGA files](inputs_public/tcga/) · [Supplementary register](supplementary/File_register.csv)

## 2. GEO expression results

| GEO series | Tumours | Reference specimens | Higher genes | Lower genes | KPNA2 log₂ difference | Adjusted P |
|---|---:|---:|---:|---:|---:|---:|
| GSE84402 | 14 | 14 | 440 | 407 | +1.84 | 0.0129 |
| GSE101685 | 24 | 8 | 516 | 785 | +2.09 | 8.07 × 10⁻⁶ |
| GSE62232 | 81 | 5 | 413 | 459 | +1.56 | 0.00588 |

We evaluated 20,848 genes per series. Higher and lower counts required an absolute log₂ difference ≥1 and a false discovery rate (FDR) below 0.05. GSE84402 supplied matched pairs. The ten reference arrays in GSE62232 represented five biological specimens.

[GEO data and GPL570 annotation](inputs_public/geo/) · [Supplementary Tables S2.1–S2.5](supplementary/#download-the-files)

## 3. Meta-analysis and sensitivity

| Analysis | Higher | Lower | Concordant genes | Immune subset |
|---|---:|---:|---:|---:|
| Primary random effects | 384 | 565 | 949 | 167 |
| GSE101685 paired subset | 366 | 499 | 865 | 151 |
| Omit GSE84402 | 377 | 547 | 924 | 158 |
| Omit GSE101685 | 352 | 469 | 821 | 141 |
| Omit GSE62232 | 466 | 658 | 1,124 | 200 |

The pooled KPNA2 difference was **+1.79 log₂ units** (95% CI 1.46–2.11, adjusted P = 5.39 × 10⁻²⁵). With only three studies, the uncertainty estimate matters. Modified Hartung–Knapp inference gave nominal P = 0.00859 and adjusted P = 0.292 for KPNA2. No gene met the complete selection rule under that sensitivity analysis.

[Gene-level estimates](correction/tables/meta_corrected_log2FC.tsv) · [Sensitivity results](correction/tables/meta_sensitivity_summary.tsv)

## 4. Molecular and protein findings

| Gene | Matched tumours | Copy number ρ | Methylation ρ | Gain | High-level amplification | CPTAC protein log fold change |
|---|---:|---:|---:|---:|---:|---:|
| KPNA2 | 364 | +0.345 | −0.202 | 36.0% | 4.4% | +0.793 |
| EZH2 | 364 | +0.158 | −0.248 | 32.4% | 1.6% | +0.472 |
| AURKB | 364 | −0.034 | −0.321 | 3.6% | 0.0% | +0.453 |

Spearman ρ measures association with gene expression. Of 131 KPNA2 gains, 115 were low-level gains and 16 were amplifications. The protein contrasts come from separate published summaries. Ten of 12 tumour specimens had medium or high KPNA2 staining.

| Recurrent nonsynonymous variants | Patients affected out of 358 | Frequency |
|---|---:|---:|
| TP53 | 108 | 30.2% |
| TTN | 97 | 27.1% |
| CTNNB1 | 95 | 26.5% |
| MUC16 | 60 | 16.8% |
| ALB | 47 | 13.1% |

[Multi-omics results](correction/tables/omics_reanalysis.tsv) · [Variant frequencies](correction/tables/nonsynonymous_gene_frequency.tsv) · [Protein summaries in S4](supplementary/File_register.csv)

## 5. TCGA survival and model development

### KPNA2 and overall survival in TCGA

| Cox analysis | Patients | Deaths | HR per expression SD (95% CI) | Nominal P |
|---|---:|---:|---:|---:|
| KPNA2 alone | 304 | 130 | 1.66 (1.39–1.97) | 1.28 × 10⁻⁸ |
| Age and stage, complete cases | 237 | 70 | 1.57 (1.23–2.00) | 0.000270 |
| Age and stage, missingness indicators | 304 | 130 | 1.57 (1.31–1.88) | 1.28 × 10⁻⁶ |

Of the 67 patients excluded by complete-case analysis, 60 died. The proportional hazards test for KPNA2 gave P = 0.047 in complete cases and 0.078 with missingness indicators. We interpret hazard ratios (HRs) as summaries across follow-up.

### Internal prediction performance

KPNA2 was the only gene selected in all five outer training folds. The number of retained genes ranged from 2 to 27. We fitted the final ten-gene score separately in all 304 eligible training patients.

| Horizon | Cases / controls | Gene AUC | Clinical AUC | Gene Brier score | Clinical Brier score |
|---|---:|---:|---:|---:|---:|
| 12 months | 58 / 207 | 0.730 | 0.627 | 0.151 | 0.161 |
| 36 months | 105 / 71 | 0.686 | 0.643 | 0.230 | 0.236 |
| 60 months | 121 / 28 | 0.622 | 0.701 | 0.247 | 0.214 |

Higher area under the curve (AUC) and lower Brier scores indicate better performance. The clinical comparator performed better at five years, when 28 controls remained. We evaluated the two models separately. The incremental value of adding gene expression to clinical information remains unknown.

[Clinical sensitivity](correction/tables/PH_missingness_sensitivity.tsv) · [Fold metrics](correction/tables/nested_fold_metrics.tsv) · [Time-dependent performance](correction/tables/nested_horizon_metrics.tsv) · [S5 ZIP](supplementary/S05_TCGA_survival.zip)

<a id="external-overall-survival-results"></a>

## 6. External overall survival results

| Series | Genes | Patients | Deaths | HR per training SD (95% CI) | P | Harrell’s C |
|---|---:|---:|---:|---:|---:|---:|
| GSE76427 | 10 | 115 | 23 | 1.37 (0.89–2.11) | 0.158 | 0.599 |
| GSE116174 | 10 | 64 | 27 | 1.28 (0.88–1.84) | 0.196 | 0.584 |
| GSE14520, exploratory | 9 | 221 | 85 | 1.49 (1.20–1.85) | 0.000347 | 0.611 |

These analyses used cohort-specific expression standardization with fixed TCGA coefficients. Both complete-panel confidence intervals include a hazard ratio of 1. The exploratory reduced score cannot establish performance of the full model.

GSE14520 lacked CFHR3. The nine-gene association remained after age and stage adjustment (HR 1.29, 95% CI 1.03–1.61, n = 219). ICGC LIRI-JP could not be evaluated. See [Section 13](#13-additional-statistical-checks) for KPNA2 alone.

[Results table](frozen_validation/tables/external_validation.tsv) · [Concordance plot](frozen_validation/figures/external_C_index.pdf) · [Coefficients](frozen_validation/tables/frozen_coefficients.tsv) · [Verification](frozen_validation/tables/verification.tsv)

## 7. STRING and regulatory networks

| STRING v12 network | Mapped proteins | Associations | Components | Largest component | Isolates |
|---|---:|---:|---:|---:|---:|
| Immune-associated genes | 167 | 298 | 61 | 100 | 54 |
| Separate 23-gene panel | 23 | 1 | 22 | 2 | 21 |

| KPNA2 neighbour | STRING score | KPNA2 neighbour | STRING score |
|---|---:|---|---:|
| CDK1 | 848 | KIF23 | 778 |
| BIRC5 | 818 | RACGAP1 | 714 |
| UBE2C | 806 | CDC20 | 712 |

We retained scores ≥700 on the 0–1,000 scale. The six neighbours formed all 15 possible pairwise associations. STRING supports functional associations and cannot confirm physical binding. Among genes with higher tumour expression, E2F1 and TP53 target sets had 22 and 23 overlaps, respectively.

[Network figure](correction/figures/STRING_immune.pdf) · [Edges](correction/tables/STRING_immune_edges.tsv) · [Network statistics](correction/tables/STRING_summary.tsv) · [S7 ZIP](supplementary/S07_Networks.zip)

## 8. Functional enrichment

| Preranked GSEA collection | Tested | FDR < 0.05 | Positive NES | Negative NES |
|---|---:|---:|---:|---:|
| [Hallmark](correction/tables/GSEA_MSigDB_Hallmark_2020.tsv) | 50 | 26 | 11 | 15 |
| [KEGG](correction/tables/GSEA_KEGG_2021_Human.tsv) | 305 | 101 | 38 | 63 |
| [Reactome](correction/tables/GSEA_Reactome_2022.tsv) | 1,148 | 518 | 455 | 63 |

Positive normalized enrichment scores (NES) included E2F targets (+2.88), mitotic cell cycle (+2.74) and KEGG cell cycle (+2.30). Negative scores included xenobiotic metabolism (−2.80) and complement and coagulation cascades (−2.90).

| Gene Ontology overrepresentation | Terms tested per direction | Higher-expression set | Lower-expression set |
|---|---:|---:|---:|
| Biological process | 3,469 | 103 | 105 |
| Cellular component | 321 | 14 | 16 |
| Molecular function | 657 | 9 | 33 |

The last two columns count significant terms against the full discovery background. Gene sets overlap. We tested Gene Ontology separately from the three ranked collections.

[Overrepresentation results](correction/tables/ORA_summary.tsv) · [Gene ranking](correction/tables/GSEA_rank.tsv)

## 9. Immune expression signatures

| ESTIMATE signature | KPNA2 ρ (n = 371) | Adjusted P | 23-gene score ρ (n = 304) | Adjusted P |
|---|---:|---:|---:|---:|
| Stromal | −0.195 | 0.000490 | −0.363 | 2.10 × 10⁻¹⁰ |
| Immune | +0.076 | 0.212 | −0.170 | 0.00299 |
| Composite | −0.043 | 0.410 | −0.275 | 1.67 × 10⁻⁶ |

| KPNA2 association family | Significant / tested | Selected correlations |
|---|---:|---|
| Hallmark single-sample scores | 31 / 50 | G2–M checkpoint +0.802, E2F targets +0.796 |
| MCP-counter populations | 8 / 10 | Endothelial cells −0.318, monocytic lineage +0.251 |
| Checkpoint transcripts | 8 / 10 | CTLA4 +0.277, CD276 +0.251, ICOS +0.236 |

Individual features varied even though the global immune score showed little association with KPNA2. Expression-derived signatures cannot establish absolute cell counts or predict treatment response here.

[ESTIMATE results](correction/tables/ESTIMATE_correlations.tsv) · [MCP-counter figure](correction/figures/MCPcounter_KPNA2.pdf) · [All correlations](correction/tables/immune_pathway_checkpoint_correlations.tsv) · [S9 ZIP](supplementary/S09_Immune_scores.zip)

## 10. CIBERSORT and TIMER2

| Published PanImmune subset | Predictor | Patients | Cell types in FDR family | FDR < 0.05 |
|---|---|---:|---:|---:|
| All primary tumours | KPNA2 | 371 | 22 | 11 |
| Fit P < 0.05 | KPNA2 | 49 | 22 | 2 |
| All score-matched tumours | 23-gene score | 304 | 22 | 4 |
| Fit P < 0.05 | 23-gene score | 44 | 22 | 0 |

| Cell fraction | GDC ρ with KPNA2 | TIMER2 ρ with KPNA2 | GDC ρ after fit filter |
|---|---:|---:|---:|
| Resting memory CD4 T cells | −0.134 | −0.196 | −0.421 |
| Activated memory CD4 T cells | +0.234 | +0.235 | +0.400 |

Nine KPNA2 associations passed FDR correction in the same direction in both full-cohort sources. TIMER2 reuses TCGA patients. Only 49 of 371 tumours passed the GDC fit filter. The estimates come from published CIBERSORT fractions. No CIBERSORTx run was completed.

[PanImmune results](public_cibersort/tables/CIBERSORT_correlations.tsv) · [Cross-source comparison](public_cibersort/tables/GDC_TIMER2_cross_source_comparison.tsv)

## 11. Virtual screening and docking

| Target | Screened entries | Runs / poses | Lowest-scoring compound | ZINC identifier | Vina score (kcal/mol) |
|---|---:|---:|---|---|---:|
| AURKB | 100 | 5 / 45 | Bolazine | ZINC000008214506 | −13.0 |
| EZH2 | 100 | 5 / 45 | R428 | ZINC000051951668 | −11.5 |
| KPNA2 | 100 | 5 / 45 | Bolazine | ZINC000008214506 | −11.7 |

These values come from the first-ranked poses in the docking outputs. Across the 15 poses checked, minimum heavy-atom distances ranged from 2.87 to 3.30 Å. All poses lay within the configured grids. The geometric checks do not establish binding affinity or selectivity.

[Screening records](research_archive/screening.tsv) · [Pose audit](correction/tables/docking_pose_audit.tsv) · [S11 ZIP](supplementary/S11_Docking.zip)

## 12. ADMET predictions

The 15 docking records mapped to 12 distinct structures. ADMET-AI returned 41 model endpoints and 11 descriptors per structure, giving 624 values.

| Compound | Molecular weight (Da) | logP | hERG score | Liver injury score | Predicted protein binding |
|---|---:|---:|---:|---:|---:|
| Bolazine | 604.96 | 9.08 | 0.502 | 0.061 | **109.57% — invalid** |
| R428 | 506.66 | 4.88 | 0.973 | 0.839 | 96.90% |

| Endpoint outside its bounds | Predictions flagged | Reason |
|---|---:|---|
| Plasma protein binding | 3 | Above 100% |
| Steady-state distribution volume | 4 | Negative |
| Hepatocyte clearance | 1 | Negative |

We retained the eight flagged values for audit and excluded them from physiological interpretation. The classification scores are model outputs. Experimental binding, efficacy and safety remain untested.

[All properties](admet_cibersortx/tables/ADMET_AI_all_endpoints.tsv) · [Flagged predictions](admet_cibersortx/tables/endpoint_bound_flags.tsv) · [S12 ZIP](supplementary/S12_ADMET.zip)

## 13. Additional statistical checks

These additional manuscript analyses are summarized here separately from the S1–S12 download set.

### External survival for KPNA2 alone

| Series | Patients / deaths | HR per cohort SD (95% CI) | Nominal P | Age- and stage-adjusted HR (95% CI) | Adjusted model n |
|---|---:|---:|---:|---:|---:|
| GSE76427 | 115 / 23 | 1.28 (0.82–2.01) | 0.283 | 1.34 (0.83–2.15) | 114 |
| GSE116174 | 64 / 27 | 1.46 (0.99–2.15) | 0.057 | 1.49 (0.97–2.28) | 64 |
| GSE14520 | 221 / 85 | 1.21 (0.96–1.51) | 0.099 | 1.12 (0.90–1.40) | 219 |

All six confidence intervals include 1. These estimates use a cohort SD of KPNA2 expression. [Section 6](#6-external-overall-survival-results) uses a training SD of the multigene score.

### Paired internal validation and calibration

| Held-out metric | Estimate | Conditional 95% bootstrap interval |
|---|---:|---:|
| Gene model C | 0.684 | 0.632–0.735 |
| Clinical model C | 0.627 | 0.573–0.684 |
| Paired difference | +0.057 | −0.016 to +0.121 |

The 2,000 paired resamples held the fitted predictions fixed. The interval for the difference includes zero and excludes uncertainty from repeating feature selection.

| Three-year mortality quartile | Patients | Gene model prediction | Kaplan–Meier estimate |
|---|---:|---:|---:|
| Q1, lowest | 76 | 25.6% | 27.1% |
| Q2 | 76 | 40.2% | 40.5% |
| Q3 | 76 | 48.6% | 41.0% |
| Q4, highest | 76 | 70.8% | 72.6% |

These S13e values use direct quartile assignment for all 304 patients. They supersede the earlier rounded-boundary grouping in S5.5.

### Proliferation signatures after excluding KPNA2

| Hallmark set | Original single-sample ρ | Genes remaining | Mean standardized expression ρ without KPNA2 |
|---|---:|---:|---:|
| E2F targets | 0.796 | 186 | 0.798 |
| G2–M checkpoint | 0.802 | 183 | 0.757 |
| MYC targets V1 | 0.763 | 187 | 0.668 |

Positive correlations persisted when we excluded KPNA2 and changed the scoring method. This supports a shared expression pattern without establishing causality.

[Clinical interpretation](DISCUSSION.md#survival-and-clinical-significance) · [Research priorities](DISCUSSION.md#research-priorities) · [Back to results index](#objectives-and-hypotheses)

## Data and results

This retrospective study archive contains coded, participant-level clinical and molecular records as well as aggregate results. Use these files for research and do not attempt re-identification. Supplied expression matrices are processed measurements. Raw sequencing reads and microarray CEL files were not supplied. Source datasets remain subject to their original terms of use. This research has no established clinical application.

| Location | Contents |
|---|---|
| [Input inventory](inputs_public/inventory.tsv) | File names, original sizes, SHA-256 digests and disposition of all 16 uploads |
| [GEO](inputs_public/geo) | GSE62232, GSE84402, GSE101685 and GPL570 |
| [TCGA](inputs_public/tcga) | Clinical and sample metadata, expression, copy number, methylation and somatic mutations |
| [Screening](inputs_public/screening) | Original three-sheet workbook with 300 screening records |
| [Research archive](research_archive) | Immune sets, screening TSV, docking structures and poses, 10 interaction and docking tables, sensitivity analyses, earlier figures, scripts and tables |
| [Derived data](derived) | Score and sample tables, model inputs, PNG figures and a linear RSEM mixture prepared for CIBERSORTx |

### Restore and check files

Download the full repository and extract it first, or clone it. In a clean checkout, run the following from the root using Python 3.10 or newer.

```bash
python restore_data.py
```

The script uses only the Python standard library. It joins split gzip files, decompresses the XZ and gzip inputs, checks the 12 standalone research inputs against their original hashes, verifies the mixture and extracts the result packages. It stops if an existing output differs. Keep the numbered parts together. The [file manifest](SHA256SUMS) covers the distributed files except the manifest itself. On Linux run `sha256sum -c SHA256SUMS` before extraction.

### Scope and provenance

The two methylation uploads were byte-identical. One copy is stored. The file named Clinical.tsv contained writing instructions. Clinical outcomes come from gdc_clinical.tsv. The original mixed ZIPs were unpacked selectively. Unpublished manuscript drafts, temporary files, executable binaries and PLIP session links are omitted. The two docking ZIPs together preserve 136 original research files for the three targets, including all 15 runs and 135 poses. The reconstructed docking ZIP has different packaging. The report tables preserve the original table order within each target. No MD trajectories are included.

Files labeled historical preserve earlier analyses and can contain superseded estimates. In particular, historical diagnostic ROC analysis concerns tissue classification. For external survival estimates use frozen_validation. The GEO series and platform are available through [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/). Related TCGA-LIHC data are available through [GDC](https://portal.gdc.cancer.gov/projects/TCGA-LIHC), [UCSC Xena](https://xenabrowser.net/) and [cBioPortal](https://www.cbioportal.org/). Refer to the inventory for exact input hashes.

## Analysis folders and model versions

| Folder | Scope |
| --- | --- |
| correction | GEO differential expression, nested TCGA survival analysis, multi-omics, STRING, GO, KEGG, Reactome, Hallmark, immune estimates and docking audit |
| frozen_validation | Revised 10-gene score, coefficients, cross-platform assessment, Kaplan–Meier figures and verification results |
| public_cibersort | Published GDC and TIMER2 estimates linked to KPNA2 and the archived risk score |
| admet_cibersortx | ADMET-AI predictions for 12 molecules across 15 runs and separate CIBERSORTx preparation scripts |
| extension | Reference download helper |

The STRING signature network and archived risk correlations refer to the earlier 23-gene model. The revised 10-gene score was fitted in 304 TCGA-LIHC patients after training-only tuning. Its complete-panel association with overall survival was inconclusive in GSE76427 and GSE116174. GSE14520 lacked CFHR3 and supports exploratory analysis of nine genes only. See [the survival report](frozen_validation/Survival_report.md). ICGC LIRI-JP could not be evaluated. No CIBERSORTx run was completed. Docking and ADMET predictions lack experimental confirmation.

## Reproduce external scoring

Run these commands from the repository root in a fresh Python environment. Downloads require internet access. Work in a separate copy since rerunning analyses can overwrite results.

```bash
python -m pip install numpy==2.3.5 pandas==2.3.3 scipy scikit-survival==0.28.0 scikit-learn==1.9.1 lifelines==0.30.3 matplotlib xlrd
python frozen_validation/scripts/download_geo.py
python frozen_validation/scripts/evaluate.py
GSE76427_LOG2_ONLY=1 python frozen_validation/scripts/evaluate.py
python frozen_validation/scripts/verify.py
```

Source URLs and hashes are listed in frozen_validation/geo_sources.tsv. Verification checks regenerated scores against summary statistics. The training baseline and saved scores are restored from derived/participant_tables.zip. To check saved estimates offline after restoration, run the verification script with NumPy, SciPy and pandas installed.

## Additional inputs

Run restore_data.py first to recreate the project layout. Some analyses also require external reference downloads, software environments or trained weights. See frozen_validation/tables/frozen_model.json for hashes. Use correction/requirements.txt in a separate environment and correction/reference_manifest.tsv for reference provenance. The analysis scripts document additional paths. The package alone cannot reconstruct every discovery analysis.

Published immune estimates are available from [GDC PanImmune](https://gdc.cancer.gov/about-data/publications/panimmune) and [TIMER2](https://timer.cistrome.org/). TIMER2 reuses TCGA patients. ADMET-AI 2.0.1 requires separate model weights. The CIBERSORTx scripts require an authorized run to obtain results.

Keep regenerated sample-level files local. Review staged files before pushing. No public reuse license has been selected.
