# Methods (English draft)

> TCR-anchored assessment of rare T-cell subpopulation detectability in FFPE spatial transcriptomics: a cautionary case of MAIT-like cells in colorectal cancer

> Statistical supplement (bootstrap AUC CIs, 999-permutation Moran's I tests, BH FDR) completed on 2026-12-23; only the optional deconvolution sensitivity analysis and repository deposition remain.


## 2.1 Study design and public datasets

This study presents a TCR-anchored evaluation of the detectability of a rare T-cell subset in FFPE spatial transcriptomics, using MAIT-like cells in colorectal cancer (CRC) as a model. No new human specimens were generated; all analyses were performed on publicly available, de-identified datasets from the Gene Expression Omnibus (GEO). Four complementary datasets from two independent study series were used (Table 1):

- **GSE164522** — single-cell RNA sequencing (scRNA-seq) and paired single-cell TCR sequencing (scTCR-seq) of 101 CD45⁺ samples from patients with colorectal cancer liver metastasis (primary tumor [PT], paired primary normal [PN], metastasis tumor [MT], metastasis normal [MN], lymph node [LN], and PBMC). Processed contig tables (`GSE164522_vdj_final.csv.gz`) and cell-level metadata (`GSE164522_CRLM_metadata.csv.gz`) were used to establish the TCR-based ground truth and its correspondence to transcriptomic clusters.

- **GSE280312** — eight independent replicates of human colon cancer dissociated tumor cells (DTCs) profiled with 5′ gene expression and paired TCR V(D)J sequencing (10x Genomics), providing an independent TCR-validated reference for transcriptomic signature performance.

- **GSE280313** — Visium V2 (55-µm spots; FFPE CytAssist) from the same study, comprising three sections (P2CRC, P3NAT, P5NAT; 10,794 in-tissue spots in total).

- **GSE280315** — Visium HD from the same study, comprising P1CRC and P3NAT. Only the 8-µm square bin matrices and their corresponding tissue-position parquet files were analysed (507,684 and 487,552 8-µm bins, respectively).

Because GSE280312, GSE280313, and GSE280315 belong to the same SuperSeries (GSE280318), TCR-defined MAIT cells from GSE280312 served as the matched single-cell reference for the two spatial platforms, whereas GSE164522 provided an external, independently generated TCR ground truth. The study was designed as a methodological assessment of assay detectability rather than a test of a biological hypothesis about MAIT-cell spatial enrichment.

## 2.2 TCR-based ground-truth definition of MAIT cells

MAIT cells were defined at the TCR level rather than by surface-marker or transcriptomic thresholds alone. For GSE164522, productive alpha chains (`productive_a = TRUE`, `chain_a = TRA`) were selected from `GSE164522_vdj_final.csv.gz`. A cell was classified as TCR-defined MAIT if its V gene contained `TRAV1-2` and its J gene was one of `TRAJ33`, `TRAJ12`, or `TRAJ20`. A stricter canonical definition additionally required the CDR3α motif `DSNYQLI`, corresponding to the canonical 12-amino-acid MAIT α chain (CAxxDSNYQLIW). One productive TRA chain per cell was retained (first occurrence) to avoid double counting. Barcodes were truncated to their 16-nucleotide cell identifier (split at the first hyphen) before joining VDJ contigs to expression metadata, because GSE164522 uses sample-specific 3′ suffixes (`-28`, `-30`, `-51`) in the expression matrix versus `-1` in the contig table; this yielded a 98.0% barcode match rate.

Tissue frequencies were computed as the number of TCR-defined MAIT cells divided by the number of cells with at least one productive TRA chain, both at the cell level and at the patient level (patients with ≥50 productive TRA⁺ cells per tissue were retained). The metastasis-normal (MN) compartment, which represents normal liver adjacent to colorectal liver metastasis, was reported separately and excluded from claims about CRC-specific enrichment because MAIT cells are physiologically abundant in the liver.

For GSE280312, filtered productive contig annotations were used; the same TRAV1-2/TRAJ criteria combined with the canonical `DSNYQLI` motif defined MAIT cells, and barcodes were likewise reduced to the 16-mer. The corresponding 5′ expression matrix was matched to the VDJ file by GSM accession (the expression GSM precedes the paired VDJ GSM by one in this series).

## 2.3 Transcriptomic signature scoring and validation

Expression matrices were normalised to counts per 10,000 (CP10K) and log-transformed as log1p(CP10K). Gene-set scores were calculated as the arithmetic mean of log1p-normalised expression across the genes present in each set. The following gene sets were predefined from established MAIT-cell biology and used unchanged across cell-level and spatial analyses:

- **MAIT core (7 genes, CORE7):** ZBTB16, KLRB1, SLC4A10, IL18RAP, IL18R1, CCR6, CXCR6. A 6-gene variant (**CORE6**) excluding ZBTB16 was used in spatial analyses after V2 revealed ZBTB16-dominated background.

- **T-cell core (TCORE7):** CD3D, CD3E, CD3G, TRAC, CD8A, CD8B, CD247.

- **Effector set (EFF8):** GNLY, NKG7, GZMB, PRF1, IFNG, CCL3, CCL4, TNF.

- **Lineage-exclusion set:** CD4, FOXP3, IL17A, RORC, TRDC, TRGC1, TRGC2, MS4A1, LYZ, S100A8, S100A9.

- **Additional diagnostic sets:** NK (NKG7, GNLY, KLRD1, NCAM1, FCGR3A, KLRF1) and epithelial (EPCAM, KRT8, KRT18, KRT19).

In each of the eight GSE280312 replicates, the ability of CORE7 to discriminate TCR-defined MAIT cells from other productive-TCR⁺ T cells was quantified by the area under the receiver operating characteristic curve (ROC AUC), with a one-sided Mann–Whitney U test for higher scores in MAIT cells. Effector and exclusion scores were compared between the same groups to confirm that the signature captured a cytotoxic MAIT-like phenotype rather than a resting or doublet artefact. No signature parameters were fitted to the spatial datasets; all spatial scores are therefore out-of-sample applications of a TCR-validated signature.

## 2.4 Visium V2 spatial scoring and autocorrelation

For GSE280313, spot-barcode matrices were filtered to `in_tissue = 1` and joined to full-resolution pixel coordinates from the accompanying `tissue_positions.csv.gz` files. CORE7, CORE6, TCORE7, EFF8, and NK scores were computed for every in-tissue spot as described in Section 2.3. Spatial localisation was assessed by (i) Pearson correlation between CORE7 and TCORE7, (ii) the fraction of top-decile CORE7 spots that also fell in the top quartile of TCORE7, and (iii) Moran's I computed on the hexagonal Visium lattice using the six array-coordinate neighbour offsets (0, ±2), (±1, ±1). To reduce the influence of non-T-cell background, a T-cell-restricted z-score was additionally calculated within the top 25% TCORE7 spots using CORE genes other than SLC4A10 (which is absent or negligible in V2), and Moran's I was recomputed on these z-scores. Between-sample differences were interpreted descriptively because the three sections (P2CRC, P3NAT, P5NAT) were not derived from matched patients.

## 2.5 Visium HD 8-µm bin processing

For GSE280315, the filtered feature-barcode HDF5 matrices and gzipped `tissue_positions.parquet.gz` files were downloaded at the individual GSM level. Bin size was parsed directly from barcodes using the regular expression `^s_(\d{3})um_(\d+)_(\d+)(?:-\d+)?$`; only 8-µm bins (`s_008um_ROW_COL`) were retained, and their grid row/column indices were extracted for spatial autocorrelation. Bins were aligned to tissue coordinates by barcode against the parquet table. Two scoring scales were computed: (i) log1p(CP10K) gene-set means, mirroring the cell-level pipeline, and (ii) raw UMI sums for CORE6 (core_UMI) and TCORE7 (Tcore_UMI), together with the number of distinct genes detected within each set and within CD3D/CD3E/CD3G/TRAC. Raw UMI counts were used for the primary depth-controlled comparison because log1p(CP10K) discretisation on sparse bins produces frequent ties and depth-dependent thresholds.

## 2.6 Depth-controlled primary comparison and sensitivity analyses

**Exploratory T-cell-restricted analysis.** In each sample, T-cell-rich bins were initially defined as bins with total UMI ≥50 and TCORE7 score in the top 25% of candidate bins, mirroring the V2 approach; a z-score of CORE6 (excluding ZBTB16) within these bins and a 4×4 aggregation into 32-µm meta-bins were computed, with eight-neighbour Moran's I quantifying spatial clustering.

**Primary depth-controlled comparison.** To remove the confounding effect of the ~6-fold difference in median UMI depth between P1CRC (147) and P3NAT (23), both samples were restricted to a common total-UMI window of 50–250. Within this window, a strict T-cell bin was defined as ≥2 genes detected among CD3D/CD3E/CD3G/TRAC *and* ≥2 TCORE7 UMI. For strict T-cell bins, we reported the median total and Tcore UMI, the CORE6 ≥1 and ≥2 UMI detection rates, the core_UMI/Tcore_UMI ratio, the number of bins with core_UMI z > 2, per-gene detection rates for each CORE6 member and ZBTB16, and eight-neighbour Moran's I on core_UMI and its z-score. Between-sample differences in CORE6 detection were tested with a two-sided Fisher exact test.

**Depth-matching sensitivity.** Three independent depth-control strategies were compared: (1) the common 50–250 UMI window with relative T-rich thresholding on log1p(CP10K) scores; (2) binomial thinning of the deeper P1CRC matrix to the P3NAT median depth (retention probability p = 0.16, random seed 42), followed by T-rich thresholding; and (3) per-gene raw-UMI detection rates in UMI ≥50 T-rich bins. Discordance in effect direction across strategies was treated as evidence of depth-driven artefact rather than biological difference.

All analyses were implemented in Python 3.13.9 with NumPy 2.3.5, pandas 2.3.3, SciPy 1.16.3, scikit-learn 1.9.1, h5py 3.15.1, pyarrow 21.0.0, and Matplotlib 3.10.6; analysis scripts are available at https://github.com/Yao204-116/mait-detectability-spatial-transcriptomics (archived at https://doi.org/10.5281/zenodo.25572553, 10.5281/zenodo.25572553).

## 2.7 Statistical analysis and reporting

Continuous comparisons between two groups used the Mann–Whitney U test; categorical detection rates used the Fisher exact test with odds ratios. Diagnostic discrimination was quantified by ROC AUC, with 95% confidence intervals obtained by stratified nonparametric bootstrap (2,000 resamples, random seed 42) both within each replicate and across the eight replicate-level AUC estimates. Spatial autocorrelation was quantified by Moran's I on the appropriate lattice (hexagonal for V2, eight-neighbour square grid for HD), with two-sided and one-sided significance assessed by 999 random permutations of the spot/bin values while preserving coordinates. Multiple testing was controlled within each predefined analysis family using the Benjamini–Hochberg false discovery rate: (i) the eight within-replicate signature-enrichment tests, (ii) the six V2 Moran's I permutation tests, (iii) the four HD Moran's I permutation tests, and (iv) the seven gene-level Fisher exact tests within each HD depth-control family. Two-sided p < 0.05 and q < 0.05 were considered statistically significant, except for the a priori one-sided signature-enrichment test. All plots and tables were generated directly from the analysis scripts to preserve traceability.

## 2.8 Deconvolution rescue experiment and synthetic positive control

To test whether computational deconvolution could recover the MAIT-like signal from FFPE spatial data, we constructed a TCR-anchored single-cell reference from all eight GSE280312 DTC replicates (9,157 cells after quality filtering; 404 TCR-defined MAIT, 8,400 other productive T cells, 324 myeloid cells, and 29 NK cells; 19,241 unique genes detected in at least five cells). Because this reference comprises immune populations only, absolute deconvolution fractions must not be interpreted as whole-tissue cell proportions; they are used solely for relative comparison and for diagnosing false-positive allocation.

**RCTD.** Deconvolution was performed with spacexr 2.2.1 (`Reference`, `SpatialRNA`, `create.RCTD`, and `run.RCTD` with `doublet_mode = "full"`). Cell-type labels were supplied as a named factor and total UMI as column sums of the filtered matrices. For Visium V2, spots with ≥50 total UMI were retained (10,758 spots; `UMI_min = 50`); for Visium HD, 8 µm bins were aggregated in 4×4 barcode-grid blocks into 32 µm meta-bins (2,138 bins for P1CRC and 2,008 for P3NAT at ≥100 UMI; `UMI_min = 100`). Cell-type weights were taken from `results$weights` and Moran's I was computed on the corresponding lattice (hexagonal for V2, eight-neighbour square grid for HD32).

**UCASpatial-style entropy-weighted NNLS.** Following the core algorithm of Xu et al. (Nat Commun 2026), cell-identity gene expression profiles (cGEPs) were computed as the mean linear CP10K expression of each reference cell type. Gene-specific Shannon entropy across the K reference types was calculated as H_g = −Σ_c p_gc log_2 p_gc / log_2 K, and entropy weights were defined as w_g = 1 − H_g. Candidate markers were selected with Seurat `FindAllMarkers` (min.pct = 0.1, logfc.threshold = 0.15, top 300 genes per type) and retained if w_g > 0.5 (363 genes). For each spot/bin, non-negative proportions were obtained by weighted non-negative least squares (`nnls` 2.0) minimising ||diag(√w)(y − Mx)||_2^2 and normalising the fitted coefficients to sum to one. The official UCASpatial v1.6.0 R package requires RcppML ≥ 0.5.6, which is not installable in this environment (CRAN 0.3.7.1, no local C++ toolchain); we therefore implemented its entropy-weighting and WNNLS core directly, omitting the NMF cGEP-refinement step because the TCR-anchored reference labels are unambiguous. This distinction is disclosed rather than presented as an official-package run.

**Synthetic positive control.** To distinguish algorithmic insufficiency from absence of spatial signal, DTCs_Rep8 was held out from the reference (994 test cells: 41 MAIT, 908 other T, 39 myeloid, 6 NK). For each target MAIT fraction (3%, 5%, and 10%), 100 in-silico pseudo-spots were generated by sampling 60 cells per pseudo-spot with the specified MAIT proportion, summing raw counts across the sampled cells, and scaling each pseudo-spot to 20,000 total UMI. Both deconvolution procedures were applied to the same 300 pseudo-spots, and mean estimated MAIT fraction, bias, and detection rate (>1%) were compared against the known ground truth.
## 2.9 Data and code availability

All datasets analysed in this study are publicly available from the Gene Expression Omnibus under accessions GSE164522, GSE280312, GSE280313, and GSE280315 (SuperSeries GSE280318). Processed result tables and figures are provided as Supplementary Files; analysis scripts are deposited at https://github.com/Yao204-116/mait-detectability-spatial-transcriptomics (archived at https://doi.org/10.5281/zenodo.25572553, 10.5281/zenodo.25572553). No ethical approval was required because only de-identified public data were analysed.
