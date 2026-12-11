# Multiome Pipeline Change Log

All notable changes, architectural updates, and code modifications for this repository are documented in this file.

---

## [Current - 2026-12-11]
### Added
- **`07_InferCNV_scRNA_Naive_vs_Informed.Rmd`**: Standalone snRNA-seq copy-number inference notebook pairing a complete beginner's reference guide to `InferCNV` (`CreateInfercnvObject`, `run`, `cutoff`, `window_length`, `denoise`, `HMM = "i6"`, `BayesMaxPNormal`, `analysis_mode`) with two contrasting implementations:
  - **Part 1 (Naive / Innocent Per-Sample Mode):** Runs each sample (`GG001AC`, `GG001IF`, `GG001AMY`, `GG001TB`) independently on unsupervised `seurat_clusters` with `ref_group_names = NULL` (reference-free global mean baseline) to illustrate cell-type expression artifacts.
  - **Part 2 (Biologically Informed Pooled Dual-Baseline Mode + Multiome Consensus):** Pools all 4 matched Patient `GG001` regions with Wang 2025 `type_updated` labels (`sample__celltype`), builds a deterministic autosomal `hg38` gene-order table (`chr1`–`chr22`) from `EnsDb.Hsapiens.v86`, runs Dual Baselines (**Run A:** `GG001AC` Glial lineage vs. **Run B:** `GG001AC` TME) with `analysis_mode = "subclusters"` and `i6` HMM (auto-detecting `rjags`), cross-validates RNA (`InferCNV`) against ATAC (`AtaCNV` from Script `04`), and projects scores onto the RPCA-integrated RNA UMAP.
- **`08_Ganglioglioma_Neoplastic_RNA_ATAC_Profiling.Rmd`**: Standalone paired Multiome (RNA + ATAC) neoplastic state profiling notebook tailored for CNA-quiet WHO Grade 1 Ganglioglioma:
  - **Part 1 (RNA):** Scores 5 Ganglioglioma modules (`GG_CD34_Progenitor`, `MAPK_ERK_Activation`, `GG_Glioneuronal_OPC`, `Dysplastic_Ganglion_Neuron`, `Senescence_OIS`), isolates pathognomonic extravascular `CD34+` cells (masking `Vascular`), and runs a size-normalized cluster-level `GG001TB` vs. `GG001AC` enrichment + low-reference-confidence screen.
  - **Part 2 (ATAC):** Reuses Script `06` cached 4-sample consensus ATAC objects to quantify promoter + gene-body chromatin accessibility over MAPK/CD34 loci and GC-matched `chromVAR` TF motif activity for MAPK-downstream AP-1 (`FOS`/`JUN`), ETS (`ETV4`/`ETV5`/`ELK1`/`ETS1`), and glioneuronal (`SOX9`/`SOX2`/`SOX10`/`OLIG2`/`ASCL1`) regulators.
  - **Part 3 (Joint Multiome Result UMAPs):** Computes lineage-matched `GG001AC`-calibrated z-scores combining RNA + ATAC readouts, calls `Neoplastic_Multiome_High` vs. `Neoplastic_Candidate_RNA` vs. `Non_Neoplastic`, and displays paired **RNA Result UMAPs** and **ATAC Result UMAPs** (combined and split by region).

### Changed
- **Updated `ANALYSIS_REPORT.md`**: Logged the final Dual-Baseline `AtaCNV` chromosome concordance (`0/22` autosomal CNAs; `chr21` flagged as `RunB_Chromatin_Artifact`) and per-cell-type `AC_OPC` vs. `TB_All_OPC` vs. `TB_All_Astro` vs. `TB_21_FlaggedOPC` diagnostic confirming Patient `GG001` is CNA-quiet diploid at 1 Mbp ATAC resolution (`chr21` shift reflects `OLIG1`/`OLIG2` OPC chromatin openness).

---

## [2026-12-10]
### Changed
- **Upgraded `04_ATAC_CNA_Inference.Rmd` with Dual-Baseline Architecture, Profile Correlation, CNA-Quiet Guardrail & Multi-Chromosome Comparison:**
  - **Adopt #1 (Dual Baseline):** Runs **Run A (`GG001AC` Astrocyte + OPC + Tri-IPC glial baseline)** alongside **Run B (`GG001AC` Microglia + Vascular + Oligodendrocytes, auto-reusing cached Run B `.rds` files)**, computes per-cell Pearson/Spearman concordance, and flags Run-B-only chromatin-accessibility artifacts (`DualBaseline_Chromosome_Concordance.csv`).
  - **Adopt #2 (Clonal Profile Correlation):** Computes Pearson correlation (`tumor_profile_cor`) of every cell across all 4 regions against the consensus `GG001TB` autosomal log2 copy-ratio profile, requiring **both** `cna_burden_runA > 95% AC Glial Ref` and `tumor_profile_cor > 0.35` to call `"tumor_cell"` (eliminating healthy cortical neuron false positives).
  - **Adopt #3 (CNA-Quiet Guardrail):** Automatically tests `GG001TB` vs. `GG001AC` glial burden (one-sided Wilcoxon test + max chromosome shift) and prints a clear warning if patient `GG001` is CNA-quiet.
  - **Adopt #4 (Run A vs. Run B Multi-Chromosome Profiles):** Plots Run A vs. Run B consensus chromosomal profiles across `chr1`–`chr22` highlighting canonical loci (`1p`, `chr5`, `chr6`, `chr7` [*BRAF*/*EGFR*], `chr9` [*CDKN2A/B*], `chr12`), and exports `03_cell_cna_calls.tsv`.

### Added
- **`ANALYSIS_REPORT.md`**: Created living analysis report tracking biological/technical hypotheses (**H1**–**H6**), empirical Script `04` Chunk 6 & Script `06` batch-mixing results, and the biological/mathematical rationale for Dual-Baseline `AtaCNV` upgrades.
- **Updated `TODO.md`**: Added **"Required Foundation for All 4-Sample Regulatory ATAC Analyses"** (built on Script `06` Part 2B's unified consensus peak set) and Dual-Baseline `AtaCNV` + `InferCNV` multimodal CNA consensus roadmap items.
- **`06_Batch_Effect_Verification_Unintegrated_RNA_ATAC.Rmd`**: Standalone batch-effect verification notebook embedding all 4 samples (`GG001AC`, `GG001IF`, `GG001AMY`, `GG001TB`) into shared **unintegrated** UMAP spaces (no RPCA, Harmony, or rLSI) for both modalities:
  - **Part A (Unintegrated RNA):** Merges preprocessed RNA objects (`filtered_GG001*_SCT.rds`), runs unintegrated PCA + UMAP (`dims = 1:30`), and plots 3 side-by-side UMAPs colored by **Sample of Origin** (`orig.ident` / `sample_origin`), **Transferred Label** (Script `05` Wang 2025 / Regal), and **`ScType`** (+ split-by-sample view).
  - **Part B (Unintegrated ATAC):** Unifies all 4 samples' MACS2 peaks into a shared consensus peak set (`GenomicRanges::reduce()`), re-quantifies each sample's fragments (`Signac::FeatureMatrix`), merges without integration, runs unintegrated TF-IDF + SVD (LSI) + UMAP (`dims = 2:30`), and plots colored by **Sample of Origin**, **Transferred Label**, and **`ScType`**.
  - **Part C (Quantitative Batch-Mixing Diagnostics):** Computes normalized Shannon sample-mixing entropy and single-sample dominance (%) across unintegrated RNA vs. ATAC clusters.

---

## [2026-12-09]
### Changed
- **Updated `05_Reference_Mapping_Label_Transfer.Rmd` for Wang et al. 2025 Reference:**
  - Pointed `reference_rds_path` to `/data-pure/workspace/fdervis/Ganglioglioma/Wang_Reference/wang2025_slim.rds` and `ref_celltype_col` to `"type_updated"`, outputting to `./outputs/05_Reference_Mapping_Wang2025/` so previous Regal reference outputs remain intact.
  - Added automatic detection of reference assay/normalization (`"SCT"` vs `"RNA"`/`"LogNormalize"`) and PCA/UMAP reduction names so `wang2025_slim.rds` maps cleanly out-of-the-box.
- **Upgraded `04_ATAC_CNA_Inference.Rmd` to Joint 4-Sample Patient Cohort Analysis (`GG001AC`, `GG001IF`, `GG001AMY`, `GG001TB`):**
  - Merges the 1 Mbp `AtaCNV` count matrices across all 4 samples (reusing cached `./outputs/test_<samp>/AtaCNV/input.rds` if already built) and attaches the refined transferred cell-type labels from Script `05`.
  - Uses Adjacent Cortex (`GG001AC`) normal-lineage cells (`Microglia`/`Endothelial`/`Vascular`/`Oligodendrocytes`) as the patient-matched diploid baseline (`mode = "normal cells"`), holding out **Tumor-Resident Normal cells** (`TB`/`IF`/`AMY` Microglia/Endo/Oligo) as an independent negative control directly below Cortex Normal in the genome-wide `ComplexHeatmap`.
  - Quantifies and plots regional putative tumor cell (`"tumor_cell"`) proportions across `AC -> IF -> AMY -> TB` and projects the joint 4-sample `AtaCNV` calls (6-panel + split-by-sample) onto the RPCA-integrated UMAP (`int_dynf_sct_rpca.Rds`).

---

## [2026-12-02]
### Added
- **`05_Reference_Mapping_Label_Transfer.Rmd`**: Standalone R Markdown notebook implementing Seurat `SCTransform` reference mapping (`FindTransferAnchors` + `MapQuery`) iteratively across all 4 unintegrated Ganglioglioma samples (`GG001AC`, `GG001IF`, `GG001AMY`, `GG001TB`) against an annotated `SCTransform`-normalized public reference:
  - Validates the reference `"SCT"` assay, PCA, and `uwot` UMAP model (`return.model = TRUE`, recomputing only if missing).
  - Iteratively maps each unintegrated sample (skipping `SCTransform()` if `"SCT"` is already present) and plots side-by-side native de novo UMAP, projected `ref.umap` (with reference background), and confidence-filtered UMAP (`predicted.celltype.score < 0.50` flagged as `"Low_Confidence"`).
  - Transfers `predicted.celltype`, `predicted.celltype.score`, `predicted.celltype.filtered`, `low_confidence_flag`, `unintegrated_cluster`, and `ref.umap` embeddings onto the RPCA-integrated Ganglioglioma Seurat object via exact cell-ID matching and exports integrated UMAPs (combined & split by sample).
  - Audits low-confidence cells (`predicted.celltype.score`) across every sample's unintegrated de novo clusters (violins/boxplots, per-cluster `% Low-Confidence` barplots, spatial audit UMAPs, and CSV table).
- **Updated `04_ATAC_CNA_Inference.Rmd`**: Added standalone reload chunk (`reload_saved_atacnv_for_chunk7`) and 6-panel UMAP summary including empirical `"tumor_cell"` vs. `"normal_cell"` classification (`AtaCNV_tumor_label`) and Ward clonal subtypes (`AtaCNV_subclone`).

---

## [2026-11-16]
### Added
- **`04_ATAC_CNA_Inference.Rmd`**: Standalone R Markdown notebook that imports the processed Multiome Seurat `.rds` object and runs single-cell somatic Copy Number Variation/Alteration inference directly using the **`AtaCNV`** R package (`XiDsLab/AtaCNV`) following its official `README.md` and `tutorial.R`:
  - Builds `cell_info` (`cluster`, `cell_type` = `"normal"` vs. `"tumor"`) and the 3,102-bin `hg38` cell-by-bin `count` matrix (`bin_info_hg38` / `AtaCNV::bin2str()`).
  - Runs `AtaCNV::normalize()`, `AtaCNV::plot_heatmap()`, `AtaCNV::calculate_CNV()` (and `AtaCNV::calculate_CNV_arm_level()`), `AtaCNV::CNV_score()`, and `AtaCNV::estimate_cnv_state_cluster()`, and projects the resulting CNV scores and `chr7` copy ratios onto the Multiome UMAP (`<sample_id>_AtaCNV_UMAP_summary.pdf` and `<sample_id>_multiome_merged_with_AtaCNV.rds`).

---

## [2026-11-13]
### Added
- **Data-Driven Lineage-Defining TF Discovery in [`03_Figure1E_TriModal_TF_Validation.Rmd`](file:///Users/franz/Documents/Code/Ganglioglioma/Multiome_workspace/03_Figure1E_TriModal_TF_Validation.Rmd) (Chunk 5)**: Added automated differential expression discovery (`Seurat::FindAllMarkers`) intersected with `JASPAR2020` `chromVAR` motifs and `EnsDb.Hsapiens.v86` TSS annotations to identify the **top 10–15 lineage-defining TFs specific to our dataset** across `ScType` / `Azimuth_cellType` / `seurat_clusters` (prioritizing TFs with concordant positive `chromVAR` motif activity and ordering columns along cell types for a diagonal cascade), plus CSV export (`<sample_id>_differential_lineage_TFs.csv`).
- **`03_Figure1E_TriModal_TF_Validation.Rmd`**: Standalone R Markdown notebook recreating the 3-panel multimodal validation figure (Figure 1e from Wang et al., *Nature* 2025) on the saved `<sample_id>_multiome_merged.rds` object without re-running preprocessing:
  - **Left Panel (Gene Expression):** Dot plot of % expressing cells and `[0, 1]` min-max normalized mean RNA expression across cell types (`ScType` or `Azimuth_cellType`).
  - **Middle Panel (Chromatin Accessibility):** Aggregated ATAC fragment coverage tracks (`Signac::CoveragePlot`) centered at the TSS/promoter window of each signature TF.
  - **Right Panel (Motif Activity):** `JASPAR2020` + `Signac::RunChromVAR` motif enrichment pipeline (`18_Motif_analysis.R`) and `[0, 1]` min-max normalized per-cell-type `chromVAR` activity heatmap.
- **Updated [`TODO.md`](file:///Users/franz/Documents/Code/Ganglioglioma/Multiome_workspace/TODO.md)**: Added the "Next Step: Integrating the Rest of the Paper's Analysis" roadmap (`04_Cohort_Integration_RPCA_rLSI.Rmd`, `05_Tumor_to_Normal_SingleCellNet.Rmd`, `06_Slingshot_tradeSeq_Trajectory.Rmd`).

---

## [2026-11-12]
### Added
- **Post-Processed RNA UMAP Plots Colored by `ScType` & `Azimuth_cellType`**: Updated [`process_and_merge_atac.R`](file:///Users/franz/Documents/Code/Ganglioglioma/Multiome_workspace/process_and_merge_atac.R) and [`test_process_and_merge_atac.Rmd`](file:///Users/franz/Documents/Code/Ganglioglioma/Multiome_workspace/test_process_and_merge_atac.Rmd) to verify/compute the RNA `umap` reduction and plot post-processed RNA UMAPs colored by clusters, `ScType` (from the RNA object metadata), and `Azimuth_cellType` (both inline and as Page 1 of `<sample_id>_joint_wnn_umaps.pdf`). Also preserved any pre-existing `Azimuth_cellType` metadata column from the input RNA object.
- **`ATAC_CNA_Implementation_Guide.md`**: Added technical overview and R implementation guide for single-cell ATAC copy-number alteration inference (`AtaCNA` / `AtaCNV`).
- **Post-QC ATAC & Combined Multiome Diagnostic Plots**: Expanded `<sample_id>_atac_qc_diagnostics.pdf` in [`process_and_merge_atac.R`](file:///Users/franz/Documents/Code/Ganglioglioma/Multiome_workspace/process_and_merge_atac.R) and [`test_process_and_merge_atac.Rmd`](file:///Users/franz/Documents/Code/Ganglioglioma/Multiome_workspace/test_process_and_merge_atac.Rmd) to include both Pre-Filter ATAC QC plots (with explicit threshold lines) and Post-Filter plots:
  - Post-filter ATAC violin plots (`nCount_ATAC`, `nFeature_ATAC`, `TSS.enrichment`, `nucleosome_signal`) and depth vs. TSS scatter plot on `atac_filtered`.
  - Final merged Multiome post-QC violin plots combining RNA (`nCount_RNA`, `nFeature_RNA`, mitochondrial %) and ATAC metrics on `multiome_obj`.
  - Post-QC multimodal metrics stratified by `Azimuth_cellType`.
- **`Reference_Pipeline_Comparison.md`**: Comprehensive technical walkthrough and comparison between the Kriegstein lab human cortical development 10x Multiome pipeline and our Ganglioglioma Multiome workflow.

---

## [2026-11-08]
### Changed
- **Updated Processed RNA `.rds` Paths in `test_process_and_merge_atac.Rmd` & `samples_template.csv`**: Pointed `rna_rds_path` to `/data-pure/workspace/fdervis/Ganglioglioma/RNA_QC/RNA_Pipeline/03_processed_data/filtered_<sample_id>_RNA.rds` and added all four samples (`GG001AC`, `GG001IF`, `GG001AMY`, `GG001TB`) to `samples_template.csv`.

---

## [2026-10-21]
### Added
- **Azimuth Cell-Type Annotation Integration (`Azimuth_cellType`)**: Added dedicated ingestion of Azimuth alignment predictions across both `test_process_and_merge_atac.Rmd` (Chunk 10) and `process_and_merge_atac.R` (Step 3.6b). Features automatic file format handling (CSV, TSV, RDS), candidate column detection (`predicted.celltype.l2`, `cell_type`, etc.), prefix-aware barcode harmonization, and rendering of annotated cell types onto the joint WNN UMAP.
- **`test_process_and_merge_atac.Rmd`**: Interactive, single-sample test notebook reproducing the entire ATAC QC, empty droplet avoidance, MACS2 peak cleaning, Signac QC, barcode harmonization, and multimodal WNN dimensionality reduction pipeline with separate chunks and explanatory comments.
- **`process_and_merge_atac.R`**: Modular multi-sample batch pipeline script with core `process_single_sample()` function, `optparse` CLI, standalone Signac ATAC QC, empty droplet avoidance, barcode harmonization, and recombination with pre-processed RNA Seurat `.rds` objects.
- **`samples_template.csv`**: Template sample sheet for multi-sample batch processing with support for `metadata_path` and `azimuth_path` (`sample_id,rna_rds_path,peaks_path,fragments_path,metadata_path,azimuth_path,output_dir`).
- **`submit_multiome_batch.sh`**: SLURM batch job submission script for running batch processing on cluster compute nodes.
- **Memory Cleanup (`gc()`)**: Explicit garbage collection between batch iterations to avoid memory bloat on interactive nodes.
- **CSV Whitelist in `.gitignore`**: Whitelisted `*.csv` files to enable tracking of sample sheets and configuration templates.

### Changed
- **Streamlined Execution**: Focused pipeline exclusively on Batch Mode (`--sample_sheet samples.csv`) per cluster workflow requirements.

---

## [2026-10-13]
### Added
- **`SKILLS_BREAKDOWN_AND_RECOMMENDATIONS.md`**: Detailed technical synthesis of newly added `bio-atac-seq-*` skills, comparison with existing pipeline, and scientific rationale for optimizations.
- **`TODO.md`**: Project roadmap defining upcoming scripts (03: TF Motifs & chromVAR, 04: Enhancer-Gene Linking, 05: Pseudobulk DARs, 06: Footprinting) and cluster pseudobulk peak calling.
- **`CHANGELOG.md`**: Chronological log of all major project modifications.
- **TSS Enrichment Distribution Analysis in `ATAC_Ganglioglioma.Rmd`**: Added density and distribution analysis chunk with threshold lines at 2, 3, and 4 (saved to `outputs/TSS_enrichment_distribution.pdf`) to empirically assess cutoff stringency for brain tumor/interface samples.
- **Single-Cell ATAC Noise Metrics in `ATAC_Ganglioglioma.Rmd`**: Added calculation of fraction of reads in peaks (`pct_reads_in_peaks` / FRiP) and ENCODE blacklist ratio (`blacklist_ratio`).
- **Gene Activity Matrix in `ATAC_Ganglioglioma.Rmd`**: Derived chromatin gene activity assay (`GeneActivity()`) as an orthogonal confirmation of cell type identity and chromatin-RNA concordance.
- **Corces et al. 2018 501 bp Fixed-Width Peaks in `02_Peak_Calling_MACS2.Rmd`**: Standardized MACS2 narrow peaks around summits ($\pm 250\text{ bp}$) to eliminate peak length confounding in feature counting and downstream statistical tests.
- **Statistical Significance ($q$-value) Filtering in `02_Peak_Calling_MACS2.Rmd`**: Filtered raw MACS2 calls by `neg_log10qvalue >= 2` ($q \le 0.01$).
- **Pseudobulk Peak Calling Documentation in `02_Peak_Calling_MACS2.Rmd`**: Added in-line documentation and TODO specifying future transition to per-cluster pseudobulk peak calling.

### Changed
- **Calibrated Nucleosome Signal Filter in `ATAC_Ganglioglioma.Rmd`**: Relaxed threshold from `< 2` to `< 4` following canonical Signac and ENCODE single-cell benchmarks to avoid discarding nuclei with intact nucleosomal structure.

---

## [2026-10-12]
### Fixed
- **Assay5 Fragments Dispatch in `02_Peak_Calling_MACS2.Rmd` (`59be756`)**: Fixed `UseMethod("Fragments")` failure in Seurat v5 by setting `DefaultAssay(ATAC_gang) <- "ATAC"` and explicitly targeting `Fragments(ATAC_gang[["ATAC"]])` instead of the top-level object containing the default `Assay5` RNA object.

### Added
- **Repository Documentation (`c4d16f0`, `419999f`)**: Created comprehensive `README.md` containing architecture flowcharts, file registry, cluster operating instructions, and git push history.

### Changed
- **Singularity MACS2 Output Integration (`e800be4`)**: Adapted `02_Peak_Calling_MACS2.Rmd` to ingest `.narrowPeak` output from external cluster Singularity run (`clean_fragments.bed` + MACS2), reconstruct chromatin assay via `FeatureMatrix()`, and recompute LSI and WNN embeddings.
- **Seurat Object Renaming (`23b98ea`)**: Replaced generic variable name `pbmc` with sample-specific name `ATAC_gang` across `ATAC_Ganglioglioma.Rmd` and `02_Peak_Calling_MACS2.Rmd`.

---

## [2026-10-08]
### Added
- **Automated Figure PDF Export (`7ea4b91`)**: Added PDF rendering of unannotated and scType-annotated multi-panel UMAPs directly to `outputs/`.
- **RDS Export & Step 2 Draft (`13385e1`)**: Added serialization of `Multiome_WNN_scType_Annotated.rds` and initial draft of `02_Peak_Calling_MACS2.Rmd`.
- **ATAC Quality Metrics (`de26b7a`)**: Integrated `NucleosomeSignal()` and `TSSEnrichment()` calculations into initial QC workflow.
- **Repository Initialization (`8ff65bb`)**: Set up Git tracking and `.gitignore` file rules for multiome workspace.
