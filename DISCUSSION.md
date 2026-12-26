# Discussion | KPNA2 in hepatocellular carcinoma

**KPNA2 expression consistently tracked a proliferative tumour phenotype. Its ability to predict an individual patient’s survival across cohorts remains uncertain.** We found higher KPNA2 expression in all three tumour–reference comparisons, a strong relationship with cell-cycle gene expression in TCGA-LIHC and a positive mortality association in the training cohort. In external cohorts, the mortality estimates pointed in the same direction but were too imprecise to establish prognostic performance.

[Objectives](#study-objectives) · [Hypotheses](#hypotheses-and-main-findings) · [Biological interpretation](#biological-interpretation) · [Survival](#survival-and-clinical-significance) · [Immune context](#immune-context) · [Molecular screening](#molecular-screening) · [Research priorities](#research-priorities) · [Evidence](#evidence-and-further-reading)

## Study objectives

Our central question was whether the difference in KPNA2 expression between hepatocellular carcinoma (HCC) and non-tumour liver carries information about differences in outcome **among patients who already have HCC**. These comparisons have distinct biological and clinical meanings. A gene can distinguish tumour tissue from reference tissue consistently while adding little information about which patients will die earlier.

We pursued four objectives.

1. **Establish reproducibility across expression studies.** We compared the direction and magnitude of the tumour–reference difference across GSE84402, GSE101685 and GSE62232. We examined how specimen pairing, technical replication and uncertainty across studies affected gene selection.
2. **Identify the molecular context of KPNA2.** We related expression to copy number, gene-level methylation, protein abundance, network position, proliferation and immune composition.
3. **Assess prognosis at two levels.** We examined KPNA2 alone and evaluated a KPNA2-containing multigene score. We distinguished selection stability in TCGA-LIHC from performance after transferring fixed coefficients to external cohorts.
4. **Evaluate the evidence for therapeutic follow-up.** We examined whether the geometry and predicted properties of compounds screened against KPNA2, AURKB and EZH2 justified further investigation.

## Hypotheses and main findings

The hypotheses below organize the interpretation of this retrospective study. We do not claim prospective registration.

| Working hypothesis | Main observation | Interpretation |
|---|---|---|
| HCC shows higher KPNA2 expression across discovery cohorts. | All three differences were positive, ranging from 1.56 to 2.09 log₂ units. | The direction was consistent. Genome-wide significance depended on the method used to estimate uncertainty. |
| KPNA2 marks a coordinated programme of cell division. | E2F and G2–M associations persisted after removing KPNA2 from the corresponding gene sets. | Shared expression extends beyond the contribution of KPNA2 to its own pathway scores. |
| Higher KPNA2 predicts poorer overall survival across cohorts. | The TCGA hazard ratio was 1.66 per standard deviation. All three external confidence intervals included 1. | TCGA supports an association. The external evidence remains inconclusive. |
| The ten-gene score retains useful discrimination across platforms. | Harrell’s C was 0.599 and 0.584 in the two complete-panel cohorts. | We observed modest discrimination with broad uncertainty and no established clinical benefit. |
| Strong docking scores identify compounds suitable for development. | The highest-ranking poses included compounds with physicochemical concerns and implausible predicted endpoints. | Docking generated experimental hypotheses. Binding, selectivity and safety remain unverified. |

## Biological interpretation

### The direction of the expression difference was more stable than its statistical significance

The three discovery series contributed 119 tumours and 27 biological reference specimens. This distinction matters most in GSE62232, where ten reference arrays represented five specimens. Averaging technical replicates preserved the biological sample size. In GSE84402, the paired comparison used differences within 14 tissue pairs. The agreement in direction across these designs reduces concern that one particular comparison accounted for the entire expression pattern.

The pooled difference of **1.79 log₂ units** corresponds to approximately 3.45-fold on the back-transformed scale. The conventional random-effects interval was 1.46–2.11 log₂ units. Although estimated heterogeneity was zero, three studies provide little information about the full range of effects that might occur in other settings. This uncertainty became apparent when we applied modified Hartung–Knapp inference. The nominal P value for KPNA2 was 0.00859, while the adjusted P value was 0.292 across 20,848 genes.

This distinction affects the interpretation of the entire discovery analysis. We identified 949 concordant genes under the primary rule, including 167 with an immune annotation. Leaving out one series at a time yielded 821–1,124 genes. No gene met the full selection rule under modified Hartung–Knapp inference. The primary list provides a basis for exploratory modelling, but a larger set of independent series is needed to estimate between-study variability reliably. The sensitivity of gene selection also carries forward into the network and survival analyses.

[Study-level sensitivity results](correction/tables/meta_sensitivity_summary.tsv) · [Gene-level estimates](correction/tables/meta_corrected_log2FC.tsv) · Supplementary Files 2–3

### Copy number and methylation explain different aspects of the expression pattern

Among 364 matched tumours, KPNA2 expression correlated positively with copy number (Spearman ρ = 0.345) and inversely with gene-level methylation (ρ = −0.202). These moderate associations leave substantial variation among tumours with similar genomic measurements. Of 131 tumours with a gain, 115 had a low-level gain and only 16 had high-level amplification. Reporting 36.0% as the amplification frequency would therefore obscure the most common event. High-level amplification occurred in 4.4% of the matched tumours.

Median expression increased from 10.27 in diploid tumours to 10.93 in tumours with low-level gains. The median in the smaller amplified group was 10.78. This overlap argues against assuming that each successive copy-number category produces a proportional increase in RNA abundance. A joint analysis incorporating tumour purity, chromosomal context and cell-cycle activity would help distinguish a local dosage effect from broader changes in tumour composition. The methylation measurement aggregates information at the gene level and cannot identify a causal promoter site.

The protein evidence strengthens the case for studying KPNA2 beyond the transcriptome. The liver CPTAC summary showed a positive protein log-fold change of 0.793, and 10 of 12 liver tumour specimens had medium or high immunohistochemical staining. These sources answer different questions. The proteomic contrast supports higher abundance, whereas the staining series describes variation among tumours. The latter lacked a matched normal comparison, and neither summary links RNA, subcellular localization and survival in the same patients.

[Cross-assay correlations](correction/tables/omics_reanalysis.tsv) · [Supplementary register](supplementary/File_register.csv) · Supplementary File 4

### Cell-cycle activity offers a plausible explanation for the KPNA2 signal

The strongest biological convergence involved cell division. Tumour–reference enrichment favoured E2F targets, the KEGG cell cycle and the Reactome mitotic cell cycle. Within TCGA tumours, higher KPNA2 expression also accompanied higher G2–M checkpoint, E2F and MYC target scores. These analyses use different contrasts, so their agreement is informative even though the gene sets overlap.

A potential source of circularity was that KPNA2 itself appeared in all three leading Hallmark sets. We removed it and calculated the mean standardized expression of the remaining genes. The correlations remained positive for E2F targets (ρ = 0.798), the G2–M checkpoint (ρ = 0.757) and MYC targets V1 (ρ = 0.668). We changed both the membership and the scoring method in this sensitivity analysis. It shows that direct inclusion of KPNA2 cannot fully account for the associations. It does not establish which gene regulates the others.

The STRING analysis adds context to this observation. KPNA2 connected to CDK1, BIRC5, UBE2C, KIF23, RACGAP1 and CDC20. All 15 possible associations among those six neighbours were present. This explains an apparent paradox in the network. KPNA2 was embedded in a densely connected group yet had zero shortest-path betweenness because its neighbours could reach one another directly. The topology supports functional proximity to mitotic machinery without establishing that KPNA2 controls the network or binds each partner.

Experimental liver cancer studies provide plausible mechanisms. One study implicated KPNA2-dependent nuclear import of E2F1 and TFDP1 in regulation of stathmin expression [1]. Another identified a role for PLAG1 nuclear import in HCC cell behaviour [2]. Our results are compatible with cargo-dependent effects, but bulk expression also fits a simpler explanation in which rapidly cycling cells increase expression of many transport and mitotic genes together. An important next question is whether KPNA2 contributes information after accounting for a proliferation score that excludes KPNA2.

We also observed inverse correlations with bile acid, fatty acid and xenobiotic metabolism. A possible interpretation is that proliferative tumours express fewer differentiated liver functions. Variation in the proportion of residual hepatocytes could produce a similar pattern. Cell-resolved measurements would help distinguish these explanations.

[Protein associations](correction/tables/STRING_immune_edges.tsv) · [Hallmark enrichment](correction/tables/GSEA_MSigDB_Hallmark_2020.tsv) · [Within-tumour correlations](correction/tables/immune_pathway_checkpoint_correlations.tsv) · Supplementary Files 7–9 and 13g

## Survival and clinical significance

### Clinical completeness changed which deaths contributed to the estimates

The TCGA survival cohort included 304 patients and 130 deaths. KPNA2 had the smallest univariate P value among 882 measurable candidates. The unadjusted hazard ratio (HR) was 1.66 per expression standard deviation (95% CI 1.39–1.97). Adjustment for age and stage yielded an HR of approximately 1.57 in both complete-case and missingness-indicator analyses.

The apparent stability of the point estimate deserves qualification. **Sixty of the 130 deaths occurred among the 67 patients excluded by complete-case analysis.** The complete cases therefore represented 78% of patients but only 54% of deaths. The association between missing stage and mortality further suggests that clinical completeness carried information about outcome. Median replacement and missingness indicators retained these patients, but they cannot recover unrecorded clinical characteristics or eliminate selection bias.

The proportional hazards test for KPNA2 gave P = 0.047 in complete cases and P = 0.078 when incomplete records were retained. We interpret the fitted HR as a summary over follow-up. The data leave open whether the association changes with time. Residual confounding by liver function, tumour burden, underlying liver disease and treatment may also affect overall survival.

Previous work linked nuclear KPNA2 staining to recurrence and survival after surgery [3]. A nuclear staining assay measures localization and abundance in a selected clinical population. Our bulk RNA measurements combine transcripts from multiple cell types, and overall survival captures deaths from multiple causes. These differences matter when comparing the magnitude of associations across studies.

[Clinical sensitivity analyses](correction/tables/PH_missingness_sensitivity.tsv) · Supplementary Files 1, 5 and 13h

### Stable gene selection and stable prediction are different findings

KPNA2 was the only gene retained in all five outer training folds. Its coefficient remained positive even as the number of selected genes varied from two to 27. Half of the 38 genes selected at least once appeared in only one fold. This contrast suggests that the evidence for retaining KPNA2 was more consistent within TCGA than the evidence for a particular set of companion genes. The training folds overlap, so repeated selection does not amount to five independent replications.

We performed imputation, standardization, screening and penalty selection within the training splits. This reduced the risk of information leaking from held-out outcomes into model selection. Mean held-out C was 0.684 for the expression model and 0.627 for the age-and-stage comparator. The paired difference of 0.057 had a conditional 95% bootstrap interval of −0.016 to 0.121. The interval includes zero and conditions on the fitted predictions. Repeating the complete selection process would capture another source of uncertainty.

The relative performance also changed with follow-up. Gene-model AUC exceeded the clinical AUC at 12 and 36 months, but the ordering reversed at 60 months, when only 28 patients were known to survive beyond the horizon. At 36 months, the gene model overestimated mortality in the third prediction quartile by approximately 7.6 percentage points. Decision curves likewise showed that the preferred strategy varied with the threshold. A single concordance statistic cannot describe these differences in ranking, absolute risk and potential decision benefit.

The most important unresolved comparison is a clinical model versus the **same clinical model with KPNA2 or the panel added**. We compared separate clinical and expression models. Those results cannot quantify the incremental value of ordering a molecular assay for a patient whose clinical information is already available.

[Outer-fold performance](correction/tables/nested_fold_metrics.tsv) · [Time-dependent metrics](correction/tables/nested_horizon_metrics.tsv) · [Final weights](frozen_validation/tables/frozen_coefficients.tsv) · Supplementary Files 5 and 13d–e

### External evidence sets the limit on prognostic claims

We evaluated the fixed score in two cohorts that measured all ten genes. GSE14520 lacked an eligible CFHR3 measurement, so we assessed the remaining nine weights separately. The table distinguishes KPNA2 alone from each panel. All estimates are unadjusted, with 95% confidence intervals.

| Cohort | Patients / deaths | KPNA2 alone, HR per cohort SD | Panel, HR per training SD | Panel C |
|---|---:|---:|---:|---:|
| GSE76427 | 115 / 23 | 1.28 (0.82–2.01) | 1.37 (0.89–2.11), 10 genes | 0.599 |
| GSE116174 | 64 / 27 | 1.46 (0.99–2.15) | 1.28 (0.88–1.84), 10 genes | 0.584 |
| GSE14520 | 221 / 85 | 1.21 (0.96–1.51) | 1.49 (1.20–1.85), 9 genes | 0.611 |

Both complete-panel HR intervals included 1, and both concordance intervals included 0.5. Together the two cohorts contributed only 50 deaths. These findings leave room for a clinically relevant effect, but the data are also compatible with weak discrimination. In GSE14520, the reduced score retained an association after adjustment for age and stage (HR 1.29, 95% CI 1.03–1.61). This analysis cannot establish that removing CFHR3 improves the score. The panel and the patient population changed simultaneously.

The transfer procedure fixed the coefficients and threshold but used each external cohort to standardize gene expression. A laboratory receiving one tumour specimen would need an appropriate reference distribution. Direct application of the TCGA scale after log transformation in GSE76427 classified only one patient above the threshold, illustrating the practical consequences of scale mismatch. Absolute risk calibration and single-patient use therefore remain unresolved.

GSE76427 and GSE14520 had also been examined in work on a separate 23-gene score. We treat these analyses as retrospective external assessments. We could not verify patient identities across studies or obtain linked expression and survival records for ICGC LIRI-JP. No performance estimate is attributed to that cohort.

[External assessment](frozen_validation/Survival_report.md) · [Panel estimates](frozen_validation/tables/external_validation.tsv) · [Verification](frozen_validation/tables/verification.tsv) · Supplementary Files 6 and 13a–c

## Immune context

### Cell-specific associations were more informative than the global immune score

KPNA2 showed a weak relationship with the ESTIMATE immune score (ρ = 0.076, adjusted P = 0.212) and an inverse association with the stromal score (ρ = −0.195, adjusted P = 0.00049). Individual immune features showed more varied patterns. Monocytic lineage scores correlated positively with KPNA2, whereas endothelial scores correlated inversely. CTLA4 and CD276 expression increased with KPNA2, while CD274 and PDCD1LG2 showed little association.

These observations suggest that a global average can obscure opposing patterns among cell populations. They also illustrate why an immune-gene annotation does not establish the cellular origin of an RNA signal. Proliferating malignant cells, activated lymphocytes and variation in tumour purity could each influence bulk expression. The separate 23-gene score used in immune analyses must also be distinguished from the ten-gene model evaluated for external survival.

### Deconvolution quality narrowed the findings

Among 371 primary tumours, 11 of 22 published CIBERSORT fractions were associated with KPNA2 after multiplicity correction. Nine associations had the same direction and passed correction in both GDC and TIMER2 relative estimates. The two sources share TCGA patients, so this agreement assesses consistency across estimates rather than replication in another population.

Only 49 tumours passed the deconvolution fit filter. In that subset, two associations remained below the FDR threshold. Resting memory CD4 T-cell fractions correlated inversely with KPNA2 (ρ = −0.421), whereas activated memory CD4 T-cell fractions correlated positively (ρ = 0.400). Both adjusted P values were approximately 0.049. The change from 11 findings to two may reflect loss of power, selection of a different tumour subset or sensitivity to estimation quality.

Relative fractions sum to one. An increase in one component can therefore accompany a reduction in another even when absolute cell numbers are unchanged. The opposing CD4 estimates cannot demonstrate a transition from resting to activated cells. A useful follow-up would measure absolute densities and spatial relationships between KPNA2-positive tumour cells and immune populations. Single-cell HCC research provides a precedent for distinguishing these cellular compartments [4]. We have no treatment-response endpoint with which to evaluate an immunotherapy hypothesis.

[Published CIBERSORT results](public_cibersort/tables/CIBERSORT_correlations.tsv) · Supplementary Files 9–10

## Molecular screening

### Structural plausibility and predicted exposure point to different priorities

We examined 300 screening entries and 15 docking runs comprising 135 poses. Bolazine had the lowest first-pose scores for AURKB (−13.0 kcal/mol) and KPNA2 (−11.7 kcal/mol). R428 had the lowest score for EZH2 (−11.5 kcal/mol). Screening energies and pose-file scores differed for some compounds, so we kept the two outputs separate. A favourable score for the same compound across targets also raises a selectivity question that the docking calculations cannot resolve.

All 15 first-ranked poses remained inside their configured grids, and none contained a receptor–ligand heavy-atom separation below 1.5 Å. These checks can identify obvious geometric failures. They cannot verify the binding site, measured affinity or biological effect. The absence of a native-ligand redocking benchmark further limits interpretation.

After collapsing duplicate structures, we evaluated 12 compounds across 52 properties each. Bolazine illustrates why ranking by docking energy alone is unreliable. Its calculated logP was 9.08, its predicted aqueous solubility was approximately −6.82 log₁₀(mol/L), and its predicted plasma protein binding was 109.57%. The last estimate is physically impossible. Across the panel, eight predictions exceeded endpoint bounds. We retained the raw values for audit and excluded them from physiological interpretation.

The immediate value of this analysis is to identify which assumptions would need experimental testing. For example, a compound with low predicted solubility requires evidence that sufficient free compound is present in a binding assay before a negative or positive result can be interpreted confidently. None of these calculations establishes an HCC treatment, a safe dose or clinical efficacy.

[Screening records](research_archive/screening.tsv) · [Pose geometry](correction/tables/docking_pose_audit.tsv) · [ADMET estimates](admet_cibersortx/tables/ADMET_AI_all_endpoints.tsv) · [Out-of-range values](admet_cibersortx/tables/endpoint_bound_flags.tsv) · Supplementary Files 11–12

## Research priorities

| Priority | Question | Evidence that would change the interpretation |
|---|---|---|
| 1. Independent prognosis | Does KPNA2 improve prediction beyond routinely available clinical information? | A previously untouched cohort with all ten genes, a fixed assay reference and a comparison of clinical, clinical-plus-KPNA2 and clinical-plus-panel models. Report calibration, discrimination and decision benefit at prespecified horizons. |
| 2. Panel composition | Is the association in GSE14520 attributable to the nine-gene score or the cohort? | Compare the nine- and ten-gene versions in the same patients with complete measurements. Prespecify the comparison and keep the model weights fixed. |
| 3. Biological specificity | Does KPNA2 add information beyond proliferation and tissue composition? | Joint measurements of tumour-cell nuclear KPNA2, proliferation, tumour purity and cargo localization in matched tissue, with independent confirmation of the resulting associations. |
| 4. Immune localization | Do the CD4 associations persist when cell abundance is measured directly? | Absolute cell counts and spatial or single-cell measurements in another cohort, with an explicit assessment of tumour content and cell states. |
| 5. Compound assessment | Do the nominated structures engage the intended targets at measurable free concentrations? | Orthogonal measurements of target engagement, selectivity, solubility and toxicity, with appropriate controls and independent replication. |

## Conclusion

The most consistent finding is the association of higher KPNA2 expression with a proliferative HCC phenotype. Copy-number variation, methylation and protein measurements provide complementary context. The survival analyses place a clear limit on how far we can extend this observation. KPNA2 was repeatedly selected within TCGA, yet neither KPNA2 alone nor the complete ten-gene panel showed conclusive external prognostic performance. The next decisive test is whether a fixed assay adds reproducible information to clinical assessment in an independent population.

## Evidence and further reading

Supplementary Files 1–12 follow the [repository register](supplementary/File_register.csv). References to File 13 identify additional manuscript analyses. For clarity, the single-gene external estimates above come from S13a, the paired concordance interval from S13d, exact-quartile calibration from S13e and the KPNA2-excluded pathway analysis from S13g. The repository’s [external validation table](frozen_validation/tables/external_validation.tsv) reports the multigene score. The two HRs use different standardization scales.

The following primary studies inform the biological interpretation. They are independent literature sources and contributed no additional observations to our analyses.

1. [KPNA2-dependent nuclear import of E2F1 and TFDP1 and regulation of stathmin in liver cancer](https://pubmed.ncbi.nlm.nih.gov/31783876/).
2. [PLAG1 nuclear transport and KPNA2 in hepatocellular carcinoma](https://pmc.ncbi.nlm.nih.gov/articles/PMC4122822/).
3. [Nuclear KPNA2 expression, recurrence and survival after HCC surgery](https://pubmed.ncbi.nlm.nih.gov/25031071/).
4. [Single-cell analysis of the cellular ecosystem of primary and metastatic HCC](https://doi.org/10.1038/s41467-022-32283-3).

[Return to the study overview](README.md)
