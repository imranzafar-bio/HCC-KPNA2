# Supplementary information · HCC and KPNA2

[Read the 13-page supplement](HCC_KPNA2_S1-S12.pdf) · [Browse all 360 supporting files](File_register.csv) · [Verify SHA-256 checksums](checksums.txt)

**Start with the PDF.** Each section includes a summary table, interpretation, column guide and source references. The file register maps each supporting table, figure and script to its supplement. The archive contains coded clinical and molecular data. Follow the original data-use terms and do not attempt re-identification.

## Download the files

Five supplements have direct ZIP links. Seven larger ZIPs are stored as numbered parts. To download and join a split supplement, save [combine.py](https://raw.githubusercontent.com/imranzafar-bio/HCC-KPNA2/main/supplementary/combine.py) in an empty folder, then run it with Python 3.10 or later. No additional packages are required.

| Part | Topic | Files | MiB | Download |
|---|---|---:|---:|---|
| S1 | Cohorts and data sources | 37 | 20.8 | [3 parts](parts/) · `--download 1` |
| S2 | GEO expression cohorts | 9 | 31.4 | [4 parts](parts/) · `--download 2` |
| S3 | Differential expression across cohorts | 18 | 34.9 | [5 parts](parts/) · `--download 3` |
| S4 | Molecular correlates of expression | 37 | 36.1 | [5 parts](parts/) · `--download 4` |
| S5 | TCGA survival model development | 29 | 3.2 | [ZIP](S05_TCGA_survival.zip) |
| S6 | External survival assessment | 71 | 82.0 | [11 parts](parts/) · `--download 6` |
| S7 | Protein associations and regulators | 33 | 3.3 | [ZIP](S07_Networks.zip) |
| S8 | Functional enrichment | 55 | 15.5 | [2 parts](parts/) · `--download 8` |
| S9 | Expression-based immune profiling | 12 | 2.0 | [ZIP](S09_Immune_scores.zip) |
| S10 | Published immune-cell fractions | 24 | 33.0 | [5 parts](parts/) · `--download 10` |
| S11 | Virtual screening and docking | 21 | 5.0 | [ZIP](S11_Docking.zip) |
| S12 | Predicted ADMET properties | 14 | 1.8 | [ZIP](S12_ADMET.zip) |

For example, to retrieve just S6, run the following command in the folder containing the script.

```bash
python combine.py --download 6
```

To retrieve all twelve supplements and create **HCC_KPNA2_S1-S12.zip**, run the following instead. Allow about 1 GB of free space for the downloads and reconstruction, plus space for extraction.

```bash
python combine.py --download
```

If you already have a full checkout, run `python supplementary/combine.py` from the repository root. This works offline. The script verifies all inputs, joins the split ZIPs and checks the combined archive. It stops if an existing file has a different checksum. Individual numbered parts cannot be opened separately.

## Read and reuse the evidence

1. Extract the combined archive to a new folder. Open **Start.html** locally in a recent browser. For an individual ZIP, open **Open.html** in its extracted folder.
2. Use **Contents.csv** to identify the original supporting files. Full tables retain their supplied precision. Large matrices are available as tab-delimited files.
3. To recreate a separate study directory from the complete extracted package, run `python assemble.py` there. This step copies files and checks hashes without executing the research scripts.

The revised ten-gene model is described in S5. S6 distinguishes two complete-panel external cohorts from an exploratory nine-gene analysis. S10 reports published CIBERSORT estimates and includes a CIBERSORTx input matrix. Docking scores and ADMET predictions in S11 and S12 are computational estimates.

Historical files retain earlier labels and model versions. Use the identifiers in each supplement’s contents list for citations. The 360-file count excludes guide pages, registers and assembly helpers. The [underlying analysis snapshot](https://github.com/imranzafar-bio/HCC-KPNA2/tree/2948d60e84a1e29ecc5f905f0d5732637b6f7317) predates this packaging update.
