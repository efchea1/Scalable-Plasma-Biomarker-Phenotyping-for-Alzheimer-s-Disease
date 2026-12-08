# Scalable Plasma Biomarker Phenotyping for Alzheimer’s Disease

Can a few blood tests sort older adults into meaningful Alzheimer's risk groups, and do data-driven groups agree with the standard ATN framework? This project tests that in **4,465 participants** of the Health and Retirement Study (HRS) 2016 Venous Blood Study.

## The problem

Alzheimer's disease is usually staged with the ATN framework: amyloid (A), tau (T) and neurodegeneration (N), each marked positive or negative. That framework was built on PET scans and spinal fluid, which are expensive and invasive. Plasma tests for the same markers are cheap enough to use at population scale, but two questions remain open:

- Do cutoffs set in clinic samples carry over to a national, population-representative cohort measured on a different assay?
- If you let the data group people by their four plasma markers (Aβ42/40, pTau181, NfL, GFAP), do those groups match the ATN categories, or do they find something else?

## What I built

A single R Markdown pipeline (`AnalysisReport/analysis_report.Rmd`) that takes the HRS biomarker, cognition and tracker files and:

1. **Classifies everyone into ATN profiles** with literature cutoffs, with a quartile-cutoff sensitivity analysis.
2. **Tests each biomarker against dementia status**: logistic models adjusted for age, sex, race/ethnicity and education, compared with a covariates-only model, on the full sample and a 30% held-out test set.
3. **Finds data-driven groups** with k-means (k chosen with the elbow method, silhouette and NbClust; stability checked on 50 bootstrap resamples and by bootstrap Jaccard), then compares them with ATN.
4. **Learns a nonlinear representation** with a variational autoencoder (keras/TensorFlow) and compares it with PCA, UMAP and t-SNE.
5. **Weights results to the US population** with the HRS survey design (`PVBSWGTR`, strata and clusters).

## Screenshots

**Biomarker distributions.** The four plasma markers on the log scale. Aβ42/40 has a very narrow range, so a small change in its cutoff moves many people between A+ and A−.

![Distribution of the four plasma biomarkers](Figures/biomarker_violin_plot.png)

**How many groups?** The 24 NbClust indices that gave an answer did not agree: 9 favoured 2 clusters, 6 favoured 6, and 5 favoured 4.

![NbClust votes for the number of clusters](Figures/nbclust_recommendation.png)

**The four k-means clusters** on the first two principal components (67% of the variance).

![K-means clusters on the first two principal components](Figures/cluster_plot_pca.png)

**ATN profiles against data-driven clusters.** Agreement is low (adjusted Rand index 0.119). Cluster 3 holds most people in nearly every ATN profile; only the T+/N+ profiles lean toward cluster 2. The plasma markers do not separate people along ATN lines.

![Counts of each ATN profile in each cluster](Figures/atn_cluster_heatmap.png)

## What broke + the fix

A review of the code against its own outputs (December 2026) found these problems. The code is fixed; see the note on outputs below.

- **The cluster profile table showed 0% female and 0% N+ in every cluster.** Two bugs: sex was compared as text (`GENDER == "Female"`) although HRS codes it 1/2, and a count column named `N` hid the ATN `N` column inside `summarise()`, so `mean(N == "N+")` compared a number to text. Fixed with a proper sex factor and a renamed count column.
- **Race and sex entered the models as numbers.** The race code (1, 2, 7) was treated as continuous and Hispanic ethnicity was left out. The models now use sex and race/ethnicity (White, Black, Hispanic, other) factors.
- **The ROC results could not show what a biomarker adds.** All models include age, sex, race and education, which predict dementia well on their own. The table now reports a covariates-only AUC and each biomarker's gain over it, with a DeLong test.
- **Two cutoff citations were wrong,** and the Aβ42/40 cutoff (0.067) comes from a mass-spectrometry assay, while HRS used Quanterix Simoa. The sample median (about 0.065) falls below the cutoff, so 57% of participants are A+. This is now stated as a limitation.
- **Two of the four clusters are small outlier groups.** Cluster 1 (51 people) has very high NfL, GFAP and pTau181; cluster 4 (14 people) has Aβ42/40 ratios around 0.35, against about 0.065 for everyone else, which look like measurement artifacts. Together they are about 1.5% of the sample. The high stability across bootstrap resamples (mean ARI 0.95) partly reflects how easy those outliers are to separate. Choosing k = 4 was a judgement call, since NbClust favoured 2 or 6; a rerun with outliers handled separately is the main open methods question.
- **The sample flowchart listed the whole HRS cognition file (about 41,000 people) as a step.** It now counts only Venous Blood Study participants (4,539 → 4,465).
- **The VAE was not reproducible** because TensorFlow's own random seed was not set. Fixed.
- **Paths only worked on one computer.** The modular scripts pointed to `C:/Users/...`; everything now runs from the repository root.

**Note on outputs.** The HRS data are restricted and I no longer have access, so the corrected code has not been rerun. The figures above do not depend on the fixes (clustering uses only the four biomarkers, and the ATN cutoffs did not change). These committed outputs come from the old code and should not be cited:

- `Tables/table2_cluster_profiles.csv` (female and N+ percentages)
- `Tables/roc_comparison.csv`, `Tables/test_set_performance.csv` and `Figures/roc_*.png` (old covariate coding, no covariates-only comparison)
- `Tables/sample_flowchart.csv`
- VAE outputs in `Results/` and `Models/` (unseeded run)
- Files in `Tables/` and `Figures/` that the current report does not write, which are left over from earlier versions (for example `hosmer_lemeshow_results.csv`, `delong_auc_comparisons.csv`, `consort_flowchart.png`)

Anyone with HRS access can regenerate every output with the steps under [Running the Pipeline](#running-the-pipeline).

# Technical details

## Key Features
- ATN classification with literature-based cutoffs
- Unsupervised clustering with stability diagnostics (NbClust, bootstrapped Jaccard)
- Variational Autoencoder latent phenotyping
- Survey‑weighted population inference (HRS complex design)
- One R Markdown report that runs end to end from the repository root
- Comprehensive sensitivity analyses (cutoffs, k-selection, VAE architecture)

**The workflow integrates:**
* **Theory‑driven classification** using the ATN (Amyloid / Tau / Neurodegeneration) framework
* **Data‑driven unsupervised clustering** with optimal‑K selection
* **Deep learning dimensionality reduction** using a Variational Autoencoder (VAE)
* **Nonlinear visualization** (UMAP, t‑SNE)
* **Cluster stability** via bootstrapped Jaccard indices
* **Survey‑weighted analyses** using HRS sampling weights
* **Sensitivity analyses** across K, ATN cutoffs, and VAE architectures
* **Explainability** using SHAP values for VAE latent dimensions
* **Methodological comparison** across ATN, clustering, PCA, and VAE

The pipeline is designed for **scientific transparency**, **scalability**, and **reviewer‑friendly reproducibility**.

# Repository Structure

| **Folder & File** | **Description** |
|---------------|-------------|
| **AnalysisReport** | Full R Markdown pipeline (`analysis_report.Rmd`) documenting the entire workflow |
| **Archive** | Full R pipelines (`Alzheimer’s Biomarker + ATN + VAE + Omics Pipeline.R`) |
| **R_Folder** | Early draft scripts, superseded by `analysis_report.Rmd` (they use median cutoffs and local file paths; see `R_Folder/README.md`) |
| **Figures** | All exported plots (ROC curves, clustering diagnostics, VAE visualizations, UMAP/t‑SNE, etc.) |
| **Results** | Saved models, latent spaces, training histories, and serialized analysis objects |
| **Tables** | CSV outputs for all statistical tables and summaries |
| **Data** | *(Empty)* - users must obtain HRS data through the official portal; raw HRS data are not included |
| **README.md** | Project documentation (this file) |

# Running the Pipeline

The whole analysis is one R Markdown file, `AnalysisReport/analysis_report.Rmd`.

1. Put the three HRS files in `Data/`: `trk2020tr_r.sas7bdat`, `neurobiomarker_sithara.sas7bdat` and `cogimp9220a_r.sas7bdat` (see [Data/README](Data/README)).
2. Install the packages listed under [Required R Packages](#required-r-packages).
3. Knit the report from the repository root:
   ```r
   rmarkdown::render("AnalysisReport/analysis_report.Rmd")
   ```
   The report runs from the repository root and writes to `Tables/`, `Figures/` and `Results/`.

**Expected Runtime:**
- Data preparation: 5 minutes
- ATN + ROC analysis: 10 minutes
- Clustering (with NbClust): 15 minutes
- VAE training (50 epochs): 20 minutes
- Sensitivity analyses: 30 minutes
- **Total: ~1.5-2 hours** (Intel i7, 16GB RAM)

# 📊 Analysis Pipeline
### 1. Data Preparation & Quality Control
**Input:** Raw HRS SAS files
**Output:** Clean merged dataset with QC summaries
* Merge biomarker, tracking, and cognition files using HHID_PN
* Derive composite cognition score (0-27)
* Classify cognitive status: Normal / CIND / Dementia
* Generate CONSORT‑style flowchart
* Missingness analysis across biomarkers & demographics

**Key Outputs**
- `Tables/sample_flowchart.csv`
- `Tables/missing_data_summary.csv`

### 2. ATN Framework Classification

**Method:** Literature-based plasma biomarker cutoffs

**Cutoffs Applied:**
| Biomarker | Threshold | Reference |
|-----------|-----------|-----------|
| Aβ42/40 ratio | < 0.067 | Nakamura et al. 2018 *Nature* (PMID: 29420472) |
| pTau181 | > 2.2 pg/mL | Thijssen et al. 2020 *Nat Med* (PMID: 32123386); source of the 2.2 pg/mL value to be confirmed |
| NfL | > 20 pg/mL | Mattsson-Carlgren et al. 2021 *JAMA Neurol* (PMID: 33433581); to be verified |

**Output:**
- 8 ATN profiles (A±/T±/N±); participants missing one biomarker (38 people) get a profile with "NA" and are excluded from ATN comparisons

**Assay limitation:** HRS measured Aβ42/40, NfL and GFAP in plasma on Quanterix Simoa (Neurology 4-Plex E) and pTau181 in serum (Simoa Advantage V2). The Aβ42/40 cutoff of 0.067 comes from an immunoprecipitation-mass spectrometry assay, so it does not transfer directly: the sample median (about 0.065) falls below it, which makes most participants A+. The quartile-cutoff sensitivity analysis (section 8) shows how much ATN groups depend on this choice.
- Distribution tables
- Demographics by ATN group (Table 1)

**Key Files:**
- `Tables/atn_cutoff_references.csv`
- `Tables/atn_distribution.csv`
- `Tables/table1_demographics_by_atn.csv`

### 3. Biomarker Performance (ROC Analysis)

**Models:** Logistic regression adjusted for age, sex, race/ethnicity (White, Black, Hispanic, other) and education, compared with a covariates-only model on the same participants to show what each biomarker adds

**Outcome:** Dementia vs. Normal (excluding CIND)

**Validation:**
- Training set: 70% (internal fitting)
- Test set: 30% (held-out evaluation)
- 95% confidence intervals (DeLong method)

**Output:**
- Individual ROC curves with optimal operating points
- AUC comparison table
- Test set performance metrics

**Key Files:**
- `Figures/roc_*.png` (4 biomarkers)
- `Tables/roc_comparison.csv`
- `Tables/test_set_performance.csv`

### 4. Unsupervised Clustering

**Algorithm:** K-means with Lloyd's algorithm

**Optimal K Selection:**
1. **Elbow method** (within-cluster sum of squares)
2. **Silhouette analysis** (cluster cohesion/separation)
3. **NbClust consensus** (30+ validation indices)

**Validation:**
- Silhouette width
- Bootstrap stability (Jaccard index)
- Dunn index & connectivity
- Cluster centroids heatmap
- Biomarker distributions by cluster

**Cluster Characterization:**
- Demographics, biomarker profiles, cognitive status
- ATN profile composition by cluster
- Post-hoc pairwise comparisons (Wilcoxon + BH correction)

**Key Files:**
- `Figures/elbow_plot.png`
- `Figures/nbclust_recommendation.png`
- `Figures/cluster_plot_pca.png`
- `Tables/table2_cluster_profiles.csv`
- `Tables/clustering_stability.csv`

### 5. ATN-Cluster Alignment

**Metrics:**
- **Adjusted Rand Index (ARI):** Agreement adjusted for chance
- **Normalized Mutual Information (NMI):** Shared information content
- **Chi-square test:** Independence test with simulated p-values

**Visualization:**
- Contingency heatmap
- Stacked bar charts (ATN composition by cluster)

**Key Files:**
- `Tables/atn_cluster_alignment.csv`
- `Figures/atn_cluster_heatmap.png`

### 6. Variational Autoencoder (VAE)

**Architecture:**

Input (4D) → Dense(64) → Latent(2D) → Dense(64) → Output(4D)
              ↓
         z_mean, z_log_var → Sampling → Decoder

**Loss Function:**

Total Loss = Reconstruction Loss (MSE) + KL Divergence

**Training**
- 50 epochs
- Early stopping (patience = 10)
- Reduce‑LR‑on‑plateau
- Batch size = 32

**Explainability**
- **SHAP values** for latent dimensions
(Python via reticulate; optional)

**Validation**
- Reconstruction loss
- KL divergence
- Latent space silhouette
- Correlation with biomarkers
- PCA vs VAE comparison

**Files**
- `Results/encoder_model.h5`
- `Results/decoder_model.h5`
- `Results/latent_representations.RData`
- `Figures/vae_training_curves.png`
- `Figures/pca_vs_vae_comparison.png`
- `Figures/vae_latent_correlations.png`

### 7. Nonlinear Visualization (UMAP + t‑SNE)
**Purpose:** Reveal nonlinear structure in biomarker space

**Methods:**
- UMAP (default parameters)
- t‑SNE (perplexity = 30)

**Files**
- `Figures/umap_clusters.png`
- `Figures/tsne_clusters.png`

### 8. Sensitivity Analyses

**Tests Conducted:**
* Silhouette across K = 2-8
* Alternative ATN cutoffs (quartiles)
* VAE latent dimensions = 2, 3, 4, 5
* Missingness vs demographics
* Cluster robustness under resampling

**Key Files:**
- `Tables/sensitivity_k_selection.csv`
- `Tables/sensitivity_atn_cutoffs_crosstab.csv`
- `Tables/sensitivity_vae_architectures.csv`
- `Tables/sensitivity_missing_data.csv`

### 9. Survey‑Weighted Analyses (HRS PVBSWGTR)

**Design:**  
`svydesign(ids = SECU, strata = STRATUM, weights = PVBSWGTR)`

**Outputs**
* Weighted mean age by ATN
* Weighted cognition by ATN

**Files**
- `Tables/weighted_age_by_atn.csv`
- `Tables/weighted_cognition_by_atn.csv`

### 10. Comprehensive Method Comparison

**Methods Compared**
1. ATN Framework
2. K‑means Clustering
3. VAE Latent Space
4. PCA

**Criteria**
* Number of groups
* Silhouette
* Variance explained
* Cognitive association
* Interpretability
* Advantages & limitations

**Files**
- `Tables/method_comparison_comprehensive.csv`

# 📝 Publications & Citations

**Preprint:** [Link pending]  
**Published:** [Journal name, DOI pending]

# Future Work
- External validation in ADNI, AIBL, and NACC
- Equity and transportability analyses across demographic subgroups
- Survey‑weighted clustering and latent modeling
- Integration with transcriptomics or proteomics datasets
- Longitudinal modeling of cognitive decline using HRS follow-up waves

# How to Cite
If you use this code or framework in your research, please cite this repository:

Chea, E.F. (2024). Scalable Plasma Biomarker Phenotyping for Alzheimer's Disease: 
Integrative ATN Framework, Unsupervised Clustering, and Deep Learning Approaches. 
GitHub repository: [Scalable Plasma Biomarker Phenotyping for Alzheimer's Disease: Integrative ATN Framework, Unsupervised Clustering, and Deep Learning Approaches](https://github.com/efchea1/Scalable-Plasma-Biomarker-Phenotyping-for-Alzheimer-s-Disease)

# Transcriptomics integration (scaffolded)
* The repository includes commented code demonstrating how **DESeq2** could be used to integrate transcriptomic data with ATN or VAE latent structure.
* This section is **not executed** in the current analysis.

### Running the Analysis
**Full Pipeline**
**Open in RStudio**
```r
file.edit("AnalysisReport/analysis_report.Rmd")
```

Knit the document (Ctrl+Shift+K) or:
```
rmarkdown::render("AnalysisReport/analysis_report.Rmd")
```

### Required R Packages

```r
install.packages(c(
"dplyr", "tidyr", "ggplot2", "haven",
"nnet", "pROC", "keras", "tensorflow",
"corrplot", "pheatmap",

"factoextra", "cluster", "GGally",
"readr", "reshape2", "naniar",
"aricode", "ggdendro", "NbClust",

"mclust", "gridExtra", "fpc", "umap",
"Rtsne", "reticulate", "survey"
))
```

### Deep learning
```r
install.packages(c("keras","tensorflow"))
```

### Bioconductor (optional, only for the transcriptomics scaffold)
```r
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("DESeq2")
```

# License
This project's code is released under the MIT License. See the [LICENSE](LICENSE) file for details. The HRS data are not included and are governed by the HRS data use terms.

# 🤝 Connect
- **LinkedIn:** https://linkedin.com/in/emmanuel-fle-chea  
- **Email:** emmanuelf.chea@gmail.com
