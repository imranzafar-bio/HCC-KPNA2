# HCC-KPNA2
Integrative multi-omics analysis of KPNA2 in hepatocellular carcinoma (HCC), including prognostic modeling, external survival assessment, immune infiltration, protein–protein interaction networks, functional enrichment, molecular docking, and ADMET prediction.

This retrospective study archive contains coded, participant-level clinical and molecular records as well as aggregate results. Use these files for research and do not attempt re-identification. Supplied expression matrices are processed measurements. Raw sequencing reads and microarray CEL files were not supplied. Source datasets remain subject to their original terms of use. This research has no established clinical application.

## Data and results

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

## Which results belong together?

| Folder | Scope |
| --- | --- |
| correction | GEO differential expression, nested TCGA survival analysis, multi-omics, STRING, GO, KEGG, Reactome, Hallmark, immune estimates and docking audit |
| frozen_validation | Revised 10-gene score, coefficients, cross-platform assessment, Kaplan–Meier figures and verification results |
| public_cibersort | Published GDC and TIMER2 estimates linked to KPNA2 and the archived risk score |
| admet_cibersortx | ADMET-AI predictions for 12 molecules across 15 runs and separate CIBERSORTx preparation scripts |
| extension | Reference download helper |

The STRING signature network and archived risk correlations refer to the earlier 23-gene model. The revised 10-gene score was fitted in 304 TCGA-LIHC patients after training-only tuning. Its complete-panel association with overall survival was inconclusive in GSE76427 and GSE116174. GSE14520 lacked CFHR3 and supports exploratory analysis of nine genes only. See [the survival report](frozen_validation/Survival_report.md). ICGC LIRI-JP could not be evaluated. No CIBERSORTx run was completed. Docking and ADMET predictions lack experimental confirmation.

## External overall survival results

| Series | Genes | Patients | Deaths | HR per training SD (95% CI) | P | Harrell’s C |
|---|---:|---:|---:|---:|---:|---:|
| GSE76427 | 10 | 115 | 23 | 1.37 (0.89–2.11) | 0.158 | 0.599 |
| GSE116174 | 10 | 64 | 27 | 1.28 (0.88–1.84) | 0.196 | 0.584 |
| GSE14520, exploratory | 9 | 221 | 85 | 1.49 (1.20–1.85) | 0.000347 | 0.611 |

These analyses used cohort-specific expression standardization with fixed TCGA coefficients. Both complete-panel confidence intervals include a hazard ratio of 1. The exploratory reduced score cannot establish performance of the full model.

[Results table](frozen_validation/tables/external_validation.tsv) · [Concordance plot](frozen_validation/figures/external_C_index.pdf) · [Coefficients](frozen_validation/tables/frozen_coefficients.tsv)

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
