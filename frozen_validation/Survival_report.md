# External overall survival assessment in hepatocellular carcinoma

The revised 10-gene score showed modest discrimination. Both complete-panel estimates were imprecise. The strongest association came from an incomplete panel. External prognostic validity remains inconclusive.

## Manuscript text | Methods

We derived a final KPNA2-containing signature in TCGA-LIHC (304 patients, 130 deaths) from 165 immune-related candidates identified using GSE62232, GSE84402 and GSE101685. Within three-fold cross-validation, we fitted preprocessing parameters and selected the top 50 genes by univariate Cox score statistics in each training split. We selected the L1 penalty from four relative values, then repeated selection and fitting in the full training cohort. The resulting 10 coefficients and training median threshold (−0.054035) were fixed before external scoring. This is a new fit of the revised procedure, distinct from the archived 23-gene model.

We matched tumor expression to overall survival using GEO sample identifiers or microarray filenames. We collapsed unambiguously mapped probes by their median and standardized each gene across matched tumors within each external cohort using the population standard deviation, before filtering survival records. We retained positive follow-up times and binary death indicators. We used no external outcomes to tune weights or thresholds. Cox models estimated the mortality hazard ratio per training score standard deviation (0.65533). We calculated Harrell's C with 95% percentile intervals from 1,000 patient resamples with scores held fixed. Secondary analyses included a fixed-threshold log-rank test, age and ordinal stage adjustment, and cumulative/dynamic AUC with inverse censoring weights at 12, 36 and 60 months. All reported P values are nominal and two-sided.

## Manuscript text | Results

The complete score was evaluable in two external series comprising 179 records and 50 deaths. In GSE76427 (115 patients, 23 deaths), the hazard ratio was 1.37 (95% CI 0.89–2.11, P = 0.158) and C was 0.599 (95% CI 0.462–0.738). In GSE116174 (64 patients, 27 deaths), the hazard ratio was 1.28 (95% CI 0.88–1.84, P = 0.196) and C was 0.584 (95% CI 0.465–0.701). Neither fixed-threshold comparison reached significance (log-rank P = 0.270 and 0.092, respectively). Age and stage adjustment gave similar estimates (HR 1.37 and 1.26, respectively). A post hoc log2 transformation in GSE76427 yielded HR 1.41 (95% CI 0.90–2.22, P = 0.135).

In GSE14520 (GPL3921), 221 of 225 matched tumors had usable survival data, including 85 deaths. CFHR3 lacked an eligible mapping. An exploratory score using the nine remaining coefficients was associated with mortality (HR 1.49, 95% CI 1.20–1.85, P = 0.000347, C = 0.611). The adjusted HR was 1.29 (95% CI 1.03–1.61, P = 0.029, n = 219). This finding applies only to the reduced score.

## Manuscript text | Limitations

Both complete-panel cohorts showed higher estimated mortality with increasing score, but both hazard ratio intervals included unity and both concordance intervals included 0.5. Five-year AUC estimates relied on only four and ten remaining controls, respectively. Cohort-specific scaling requires a reference population and leaves single-patient transportability and absolute risk calibration unresolved. GSE14520 and GSE76427 had previously been assessed for an earlier model, limiting claims of blinded replication. Cross-study identity linkage was unavailable. The findings warrant further evaluation in an untouched cohort with compatible measurements.

## Audit notes

- ICGC LIRI-JP was excluded because attempts to retrieve linked expression and survival data via the object listing and HCCDB returned HTTP 503. No estimates were imputed.
- Use cohort_standardized rows for the main analysis. Direct application of TCGA scaling to different array units is a diagnostic only. In the post hoc log2 direct-scaling check, one patient was classified high and 114 low. The small log-rank P value for this split is unstable and should not support a claim of validation.
- These estimates concern the multigene score. They do not isolate the effect of KPNA2. No patient-level predictions should be used for care.
- The separate verification script reproduced unadjusted HRs, Wald P values, concordance, log-rank P values and 24 AUC estimates from saved scores. It does not independently recheck source annotation, adjusted fits or bootstrap intervals.
