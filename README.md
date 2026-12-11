# Ganglioglioma 10x Multiome Analysis Pipeline

This repository contains the single-cell multiomic analysis pipeline (joint single-nucleus RNA-seq and single-nucleus ATAC-seq) for Ganglioglioma samples (`GG001AC`), built with **Seurat v4/v5** and **Signac**.

The pipeline integrates gene expression and chromatin accessibility, provides cell-type annotation using **scType**, refines regulatory regions using external **MACS2** peak calling, and supports downstream multimodal analyses.

---

## Pipeline Overview & Workflow

```mermaid
flowchart TD
    CR[Cell Ranger ARC Outputs\nfiltered_feature_bc_matrix.h5\natac_fragments.tsv.gz] --> S1[Step 1: ATAC_Ganglioglioma.Rmd]
    S1 --> QC[QC Filtering\nnCount_RNA, nCount_ATAC\npercent.mt < 5%\nTSS.enrichment > 2\nnucleosome_signal < 2]
    QC --> WNN1[Dual-Modality Processing\nRNA: Normalize/PCA/UMAP\nATAC: TF-IDF/SVD/UMAP\nWNN Graph & Clustering]
    WNN1 --> SCT[scType Annotation\nBrain Marker Database]
    SCT --> OUT1[Multiome_WNN_scType_Annotated.rds\nPDFs in outputs/]
    
    CR --> M2[External MACS2 via Singularity\nclean_fragments.bed -> callpeak]
    M2 --> NP[ganglioglioma_peaks_GG001AC_peaks.narrowPeak]
    
    OUT1 --> S2[Step 2: 02_Peak_Calling_MACS2.Rmd]
    NP --> S2
    S2 --> QF[Quantify Fragments in MACS2 Peaks\nFeatureMatrix + CreateChromatinAssay]
    QF --> DR2[Refined Dimensionality Reduction\nTF-IDF, SVD LSI, UMAP\nUpdated WNN Integration]
    DR2 --> OUT2[Multiome_MACS2_Peaks.rds]
```

---

## File Registry & Module Implementation

### 1. `ATAC_Ganglioglioma.Rmd` (Step 1: Initial QC, Integration & Annotation)
* **Assigned Object:** `ATAC_gang`
* **Inputs:**
  * Count matrix: `/data-pure/sequencing/ngs/NGS2026_10893/HG38/count/cellranger/GG001AC/filtered_feature_bc_matrix.h5`
  * Fragment file: `/data-pure/sequencing/ngs/NGS2026_10893/HG38/count/cellranger/GG001AC/atac_fragments.tsv.gz`
  * Genome annotations: `EnsDb.Hsapiens.v86` (converted to UCSC / `hg38` coordinates).
* **Key Steps Implemented:**
  1. **Dual Assay Initialization:** Loads RNA counts matrix (`CreateSeuratObject`) and adds the ATAC count matrix as a `ChromatinAssay`.
  2. **ATAC & RNA QC Metrics:**
     - Computes mitochondrial percentage (`percent.mt`, thresholded at `< 5%` for single nuclei).
     - Computes ATAC signal quality: `NucleosomeSignal()` (calibrated filter `< 4`) and `TSSEnrichment(fast = FALSE)`.
     - Single-cell ATAC noise ratios: `pct_reads_in_peaks` (FRiP) and `blacklist_ratio` (ENCODE blacklist fraction `< 0.05`).
     - Empirical TSS enrichment assessment (density and depth correlation saved to `outputs/TSS_enrichment_distribution.pdf` with 2, 3, 4 reference cutoffs).
     - Quality filtering: `nCount_RNA` (500–25,000), `nCount_ATAC` (4,000–70,000), `percent.mt < 5%`, `TSS.enrichment > 2`, `nucleosome_signal < 4`, `blacklist_ratio < 0.05`.
  3. **Modality Preprocessing:**
     - RNA: Standard log-normalization, variable feature selection, scaling, PCA, and RNA UMAP (`umap.rna`).
     - ATAC: TF-IDF normalization, top feature selection (`q0`), SVD/LSI dimension reduction, and ATAC UMAP (`umap.atac`, dims 2:50).
  4. **Multimodal WNN Clustering:**
     - Weighted Nearest Neighbors (`FindMultiModalNeighbors`) combining RNA PCA (dims 1:50) and ATAC LSI (dims 2:50).
     - Joint clustering (`FindClusters(graph.name = "wsnn", algorithm = 3)` - SLM algorithm).
     - Joint WNN UMAP embedding (`wnn.umap`).
  5. **Automated Cell-Type Annotation & Gene Activity Validation:**
     - scType annotation loaded from GitHub wrapper and curated Brain marker set (`ScTypeDB_short.xlsx`).
     - Identifies astrocytes, neurons, oligodendrocytes, immune/microglia, OPCs, etc., saved in `sctype_classification`.
     - Derives `GeneActivity` assay from chromatin accessibility; generates dual RNA vs GeneActivity feature plots to confirm concordance of marker genes (*GFAP*, *MBP*, *RBFOX3*, *SOX2*, *AIF1*).
  6. **Exports:**
     - Saves high-resolution multi-panel UMAP plots to `outputs/UMAP_initial_clusters.pdf` and `outputs/UMAP_scType_annotated.pdf`.
     - Exports processed Seurat object as `Multiome_WNN_scType_Annotated.rds`.

---

### 2. `02_Peak_Calling_MACS2.Rmd` (Step 2: External MACS2 Import & Assay Refinement)
* **Assigned Object:** `ATAC_gang`
* **Inputs:**
  * Preprocessed object: `Multiome_WNN_scType_Annotated.rds`
  * MACS2 peak calls: `/data-pure/workspace/fdervis/Ganglioglioma/Multiome/MACS2_peakCalling/ganglioglioma_peaks_GG001AC_peaks.narrowPeak`
* **Cluster Pre-processing (Singularity):**
  ```bash
  # Remove comment lines from fragment file:
  zgrep -v "^#" /path/to/fragments.tsv.gz > /data-pure/workspace/fdervis/Ganglioglioma/Multiome/MACS2_peakCalling/clean_fragments.bed

  # Call high-sensitivity peaks via MACS2:
  run_singularity.sh macs2_macs3.sif macs2 callpeak \
    -t /data-pure/workspace/fdervis/Ganglioglioma/Multiome/MACS2_peakCalling/clean_fragments.bed \
    -f BED --nomodel --shift -75 --extsize 150 \
    --outdir /data-pure/workspace/fdervis/Ganglioglioma/Multiome/MACS2_peakCalling \
    -n ganglioglioma_peaks_GG001AC -g hs
  ```
* **Key Steps Implemented:**
  1. **Peak Filtering & Summit Standardization:**
     - Reads `.narrowPeak` into R; filters statistical significance at $q \le 0.01$ (`neg_log10qvalue >= 2`).
     - **Corces et al. (2018) 501 bp Fixed-Width Standardization:** Re-centers each peak on its exact summit (`start + relative_summit_pos + 1`) and resizes to 501 bp ($\pm 250\text{ bp}$).
     - Performs greedy iterative overlap removal to keep the most significant non-redundant summit when windows overlap.
     - Filters non-standard contigs (`keepStandardChromosomes(pruning.mode = "coarse")`) and removes ENCODE artefactual regions (`blacklist_hg38_unified`).
  2. **Fragment Re-quantification:**
     - Quantifies raw ATAC fragments across cells for the standardized 501 bp MACS2 peaks via `FeatureMatrix()`.
     - Reconstructs a clean `ChromatinAssay` and replaces `ATAC_gang[["ATAC"]]`.
  3. **Dimensionality Reduction & WNN Recomputation:**
     - Runs `RunTFIDF()`, `FindTopFeatures(min.cutoff = "q0")`, and `RunSVD()`.
     - Generates refined ATAC UMAP (`umap.atac.macs2`) and recomputed WNN integration (`wnn.umap.macs2`).
  4. **Exports:**
     - Saves updated Seurat object as `Multiome_MACS2_Peaks.rds`.

---

### 3. `process_and_merge_atac.R` (Modular Multi-Sample ATAC QC & RNA Recombination)
* **Purpose:** Modular batch pipeline for single-nucleus ATAC QC, empty droplet avoidance, barcode harmonization, and recombination with pre-processed RNA Seurat objects across multiple samples.
* **Key Features:**
  - Ingests pre-processed RNA Seurat objects (`.rds`) from external pipelines.
  - Automatically restricts `CreateFragmentObject` and `FeatureMatrix` scanning to validated RNA nucleus barcodes, bypassing empty droplets and speeding up quantification by up to 50x.
  - Calculates standalone Signac ATAC QC metrics (`NucleosomeSignal`, `TSSEnrichment(fast = FALSE)`). Note: explicitly avoids `ATACqc()` since `fragtk` is absent on the HPC cluster.
  - Generates comprehensive diagnostic QC PDFs (`VlnPlot`, `TSSPlot`, and `nCount_ATAC` vs `TSS.enrichment` scatter).
  - Automatically harmonizes barcode prefixes between RNA and ATAC (`RenameCells`).
  - Subsets to high-quality intersected cells, integrates ATAC `ChromatinAssay` and non-redundant metadata into the RNA object.
  - Ingests Azimuth cell-type predictions from the alignment output, attaches them to `@meta.data$Azimuth_cellType`, and renders them on the joint WNN UMAP.
  - Computes joint dimensional reductions: ATAC LSI (dims 2:30), refreshes/verifies RNA PCA (dims 1:40), and computes Weighted Nearest Neighbor (`FindMultiModalNeighbors` + `wnn.umap`).
  - Executes samples inside a `tryCatch()` block and invokes `gc()` between iterations to free memory on interactive nodes.
  - Exports `<sample_id>_multiome_merged.rds`, `<sample_id>_joint_wnn_umaps.pdf`, `<sample_id>_cell_retention_summary.csv`, and a master `batch_multiome_processing_summary.csv`.
* **Execution:**
  ```bash
  Rscript process_and_merge_atac.R --sample_sheet samples.csv [--outdir ./output]
  ```

---

### 4. Downstream Multi-Sample Analysis Modules (`03`–`08`)

#### `03_Figure1E_TriModal_TF_Validation.Rmd` — Tri-Modal Signature TF Validation (Wang et al. *Nature* 2025, Fig. 1e)
* **Purpose:** Validates single-nucleus multiome concordance by aligning three molecular readouts across cell types for the top 10–15 data-driven lineage-defining Transcription Factors (`FindAllMarkers` $\cap$ `JASPAR2020` $\cap$ `EnsDb.Hsapiens.v86`):
  1. **Left Panel (RNA DotPlot):** Fraction of cells expressing (`%`) and `[0, 1]` min–max normalized mean RNA expression.
  2. **Middle Panel (ATAC Promoter Accessibility):** `Signac::CoveragePlot()` tracks centered at each TF's canonical TSS ($\pm 1.5\text{ kb}$).
  3. **Right Panel (`chromVAR` Motif Activity):** `[0, 1]` min–max normalized genome-wide `JASPAR2020` motif deviation heatmap (includes `run_chromvar_compat()` for `Signac >= 1.16.0`).

#### `04_ATAC_CNA_Inference.Rmd` — Joint 4-Sample Dual-Baseline ATAC-CNA (`XiDsLab/AtaCNV`)
* **Purpose:** Pools 1 Mbp `hg38` ATAC fragment counts across all 4 matched Patient `GG001` regions (`GG001AC`, `GG001IF`, `GG001AMY`, `GG001TB`) and runs **Dual-Baseline `AtaCNV`** using Wang 2025 `type_updated` labels:
  - **Run A (Primary — Glial Lineage Baseline):** `GG001AC` `Astrocyte-*`, `OPC`, `Tri-IPC` diploid controls.
  - **Run B (Sensitivity Check — TME Baseline):** `GG001AC` `Microglia`, `Oligodendrocyte`, `Vascular` controls (auto-flags Run-B-only lineage chromatin artifacts such as `chr21` `OLIG1`/`OLIG2`).
  - Computes clonal profile correlation (`tumor_profile_cor`), runs a **CNA-Quiet Ganglioglioma Guardrail**, plots Run A vs. Run B chromosome profiles (`1p`, `chr5`, `chr6`, `chr7`, `chr9`, `chr12`), and projects results onto the RPCA UMAP.

#### `05_Reference_Mapping_Label_Transfer.Rmd` — Iterative `SCTransform` Reference Mapping (`Wang 2025` / `Regal`)
* **Purpose:** Iteratively maps each unintegrated sample (`filtered_GG001{AC,IF,AMY,TB}_SCT.rds`, one chunk per sample `4a`–`4d` for memory/C-stack safety) onto `wang2025_slim.rds` (`type_updated`), transfers `predicted.celltype`, `predicted.celltype.score`, and `ref.umap` by exact cell ID onto `int_dynf_sct_rpca.Rds`, and audits low-confidence cells (`< 0.50`) across de novo clusters.

#### `06_Batch_Effect_Verification_Unintegrated_RNA_ATAC.Rmd` — Unintegrated RNA & Consensus-Peak ATAC Batch Check
* **Purpose:** Embeds all 4 samples into shared **unintegrated** UMAP spaces (no RPCA/Harmony/rLSI) for both RNA and consensus-peak ATAC (`GenomicRanges::reduce()` + `Signac::FeatureMatrix()`), colors by Sample of Origin, Transferred Label, and `ScType`, and computes cluster-level normalized Shannon sample-mixing entropy. Also caches `consensus_4sample_ATAC_peaks.rds` and `consensus_atac_<samp>.rds` for downstream 4-sample ATAC scripts.

---

#### `07_InferCNV_scRNA_Naive_vs_Informed.Rmd` — snRNA-seq Copy Number Inference (`InferCNV`: Naive vs. Biologically Informed)
* **How `InferCNV` Works:** Uses raw integer snRNA-seq UMI counts (`"RNA"` `counts` layer — never `SCT` or log-normalized values), orders expressed genes along `chr1`–`chr22`, applies a **101-gene sliding-window moving average** (~5–10 Mbp resolution), subtracts a diploid normal reference baseline (`ref_group_names`), denoises residual noise around `1.0`, and optionally fits a 6-state Hidden Markov Model (`i6` HMM).
* **Core Functions & Key Parameters Used:**
  - `infercnv::CreateInfercnvObject()`: Takes `raw_counts_matrix` (sparse raw UMI counts extracted safely across Seurat v4/v5), `annotations_file` (`cell_annotations.tsv`), `gene_order_file` (`hg38_autosomal_gene_order.tsv` built automatically from `EnsDb.Hsapiens.v86` on `chr1`–`chr22` only to prevent `chrX`/`chrY` dosage artifacts), and `ref_group_names`.
  - `infercnv::run()`:
    - `cutoff = 0.1`: Minimum average count per gene across reference cells (standard for sparse 10x droplet/multiome data; `1.0` is for Smart-seq2).
    - `window_length = 101`: Number of adjacent genes averaged along each chromosome (~5–10 Mbp).
    - `cluster_by_groups = TRUE`: Clusters cells within each annotation group on `infercnv.png`.
    - `analysis_mode`: `"samples"` in Part 1 vs. `"subclusters"` (`tumor_subcluster_partition_method = "leiden"`) in Part 2 so a neoplastic subclone inside `GG001TB__OPC` can partition separately from co-resident diploid `OPC`s.
    - `denoise = TRUE`, `sd_amplifier = 1.5`, `noise_logistic = TRUE`: Soft-thresholds small expression fluctuations around `1.0`.
    - `HMM = TRUE`, `HMM_type = "i6"`, `BayesMaxPNormal = 0.5` (auto-falls back to `0` if `rjags`/JAGS is absent on HPC): Calls 6 discrete copy-number states (`1` = 0 copies through `6` = >4 copies) and filters calls with >50% posterior normal probability.
    - `scale_data = FALSE`, `resume_mode = TRUE`: Preserves fold-change amplitude and caches numbered checkpoints (`01_`–`21_`).
* **How Script `07` Contrasts Part 1 vs. Part 2:**
  - **Part 1 — The "Most Innocent" Implementation (Chunk 3, `part1_naive_per_sample`):**
    - Runs each sample (`GG001AC`, `GG001IF`, `GG001AMY`, `GG001TB`) **independently**, using only unsupervised `seurat_clusters` and **`ref_group_names = NULL`** (reference-free global mean baseline — zero Wang 2025 annotations, zero lineage matching, zero cross-sample `GG001AC` controls).
    - Demonstrates firsthand how subtracting a neuron-heavy sample average creates false cell-type expression bands (e.g., `chr6p` HLA in Microglia, `chr21` `OLIG1`/`OLIG2` in OPCs) even inside healthy `GG001AC`.
  - **Part 2 — Biologically Informed Pooled Dual-Baseline + Multiome Consensus (Chunks 4–6):**
    - **Pools all 4 matched Patient `GG001` regions** (shared germline genome + confirmed mild batch mixing in Script `06`) grouped by refined Wang 2025 `sample__celltype` labels (`informed_max_cells_per_grp = 400` stratified cap preserves rare groups while running full `subclusters` + `i6` HMM within <32 GB RAM; editable to `Inf`).
    - Runs **Dual Baselines** mirroring Script `04` `AtaCNV`: **Run A (Primary):** `GG001AC` Glial lineage (`OPC`, `Astrocyte-*`, `Tri-IPC`) vs. **Run B (Control):** `GG001AC` TME (`Microglia`, `Oligodendrocyte`, `Vascular`).
    - Computes Run A vs. Run B autosomal concordance (`chr1`–`chr22`), directly compares **`TB_OPC` vs. `AC_OPC`** and **`TB_Astro` vs. `AC_Astro`**, cross-validates **RNA (`InferCNV`) vs. ATAC (`AtaCNV` from Script `04`)** on shared chromosomes and shared nuclei, and projects Run A RNA CNV burden onto the RPCA-integrated RNA UMAP (`int_dynf_sct_rpca.Rds`).

---

#### `08_Ganglioglioma_Neoplastic_RNA_ATAC_Profiling.Rmd` — Paired Neoplastic Transcriptomic & Chromatin Profiling (RNA + ATAC)
* **Purpose:** Built specifically to isolate neoplastic cells in a **CNA-quiet WHO Grade 1 Ganglioglioma** by combining paired RNA expression and ATAC chromatin accessibility/motif footprints across `GG001AC` $\rightarrow$ `GG001IF` $\rightarrow$ `GG001TB` (+ `GG001AMY`).
* **Three-Part Architecture:**
  1. **Part 1 — Transcriptomic Neoplastic Profiling (Chunk 3, RPCA-Integrated RNA UMAP):**
     - Scores 5 curated Ganglioglioma modules via `AddModuleScore()`:
       - **`GG_CD34_Progenitor`** (`CD34`, `VIM`, `NES`, `SOX9`, `SOX2`, `ID1`, `ID3`, `EGFR`, `PDGFRA`, `PROM1`, `HES1`, `FABP7`) + explicit **extravascular `CD34+`** detection (masking `Vascular` cells so physiological endothelial `CD34` is never miscounted).
       - **`MAPK_ERK_Activation`** (`DUSP4`, `DUSP6`, `ETV4`, `ETV5`, `SPRY2`, `SPRY4`, `CCND1`, `FOS`, `FOSB`, `JUN`, `EGR1`, `IER2`, `PHLDA1`, `MAP2K1`, `BRAF`).
       - **`GG_Glioneuronal_OPC`**, **`Dysplastic_Ganglion_Neuron`**, and **`Senescence_OIS`** (*BRAF* V600E oncogene-induced senescence).
     - Runs a **data-driven cluster-level `GG001TB` vs. `GG001AC` enrichment screen** (size-normalized `log2FC`, Fisher FDR, and Wang 2025 `predicted.celltype.score` drop) and outputs a **6-panel RNA Neoplastic UMAP**, lineage-stratified regional gradient violins, and a glial marker DotPlot.
  2. **Part 2 — Chromatin Neoplastic Profiling (Chunk 4, 4-Sample Consensus ATAC UMAP):**
     - Reuses Script `06`'s cached 4-sample consensus ATAC objects (`consensus_atac_<samp>.rds`) with zero fragment recounting.
     - Quantifies **promoter (`TSS - 2 kb`) + gene-body chromatin accessibility** over the MAPK & CD34/Progenitor gene sets via sparse peak-to-gene incidence multiplication.
     - Runs fast, cached **targeted GC-matched `chromVAR` TF motif activity** for MAPK-downstream **AP-1 (`FOS::JUN`, `FOSL1`, `FOSL2`, `JUNB`, `JUND`)**, **ETS (`ETV4`, `ETV5`, `ELK1`, `ETS1`, `EGR1`)**, and **Glioneuronal (`SOX9`, `SOX2`, `SOX10`, `OLIG2`, `ASCL1`, `NFIA`, `NFIX`)** regulators, displaying a **6-panel ATAC Chromatin Neoplastic UMAP**.
  3. **Part 3 — Lineage-Calibrated Joint Multiome Composite Score & Final Result UMAPs (Chunk 5):**
     - Standardizes every RNA and ATAC axis **strictly relative to the exact same cell type in `GG001AC`** (excluding TME controls `Microglia`/`Vascular`/`Oligodendrocyte`), flags **`Neoplastic_Multiome_High`** (exceeding the 95th percentile of lineage-matched `GG001AC` controls in **both** RNA and ATAC), prints the regional summary table, and displays paired **RNA Result UMAPs** and **ATAC Result UMAPs** (combined and split by anatomical region).

---

### 5. Supporting Cluster Scripts & Documentation
* **`test_process_and_merge_atac.Rmd`**: Interactive, single-sample R Markdown test notebook mirroring the exact analytical steps of `process_and_merge_atac.R`. Designed for stepping through in RStudio with dedicated chunks and verbose commentary to validate QC cutoffs, droplet avoidance, Azimuth annotations (`Azimuth_cellType`), and WNN parameters.
* **`samples_template.csv`**: Template sample sheet for batch processing (`sample_id,rna_rds_path,peaks_path,fragments_path,metadata_path,azimuth_path,output_dir`).
* **`ANALYSIS_REPORT.md`**: Living scientific notebook logging hypotheses (**H1**–**H6**), empirical `AtaCNV` Dual-Baseline & Script `06` batch-mixing diagnostics, and the biological/mathematical rationale for pipeline design decisions.
* **`submit_multiome_batch.sh`**: SLURM batch submission script for running batch processing on cluster compute nodes.
* **`SKILLS_BREAKDOWN_AND_RECOMMENDATIONS.md`**: Technical synthesis of ATAC skills suite, standardizing 501 bp peaks, and QC calibrations.
* **`TODO.md`**: Project roadmap tracking downstream modules (TF Motifs/chromVAR, Enhancer-Gene Linking, Pseudobulk DARs).
* **`CHANGELOG.md`**: Chronological log of all repository modifications.
* **`01_QC_and_setup.R`**: Standalone testing script (untracked in Git).

---

## Cluster & Git Operating Guidelines

1. **Development & Push (Local IDE):**
   - Code edits are made locally and tracked via git.
   - Pushes update the remote repository: `git push origin main`.
2. **Execution & Pull (Cluster / RStudio Server):**
   - In the cluster repository root (`Multiome/`):
     ```bash
     git pull
     ```
   - If local modifications on the cluster conflict with pull:
     ```bash
     git restore <filename> && git pull    # to discard cluster changes
     # or
     git stash && git pull                 # to stash cluster changes
     ```
3. **Cluster SSH Authentication:**
   - Authenticated using Ed25519 key (`~/.ssh/id_ed25519` or `~/.ssh/config` entry) added to GitHub account.

---

## Git Push & Change Log

| Commit | Date | Files Modified | Description of Changes |
| :--- | :--- | :--- | :--- |
| `8ff65bb` | 2026-10-08 | `.gitignore` | Initial repository structure and gitignore configuration. |
| `de26b7a` | 2026-10-08 | `ATAC_Ganglioglioma.Rmd`, `.gitignore` | Added ATAC QC metrics (`NucleosomeSignal`, `TSSEnrichment`), standard chromosome filtering, and updated gitignore whitelist. |
| `13385e1` | 2026-10-08 | `ATAC_Ganglioglioma.Rmd`, `02_Peak_Calling_MACS2.Rmd` | Added RDS saving to step 1 and created initial MACS2 peak calling script. |
| `7ea4b91` | 2026-10-08 | `ATAC_Ganglioglioma.Rmd` | Added automatic PDF export of initial and scType-annotated UMAPs to `outputs/` directory. |
| `23b98ea` | 2026-10-12 | `ATAC_Ganglioglioma.Rmd`, `02_Peak_Calling_MACS2.Rmd` | Renamed Seurat object variable from generic `pbmc` to project-specific `ATAC_gang` across all scripts. |
| `e800be4` | 2026-10-12 | `02_Peak_Calling_MACS2.Rmd` | Updated MACS2 pipeline to import external Singularity `.narrowPeak` outputs, quantify fragment counts into new `ChromatinAssay`, and recompute dimensionality reductions. |
| `c4d16f0` | 2026-10-12 | `README.md` | Added comprehensive pipeline documentation, architecture diagrams, file registry, and structured push changelog. |
| `59be756` | 2026-10-12 | `02_Peak_Calling_MACS2.Rmd`, `README.md` | Fixed `Fragments()` generic error by explicitly targeting `ATAC_gang[["ATAC"]]` and setting `DefaultAssay` to ATAC (preventing method dispatch failure against Seurat v5 Assay5). |
| `e9e06f6` | 2026-10-13 | `ATAC_Ganglioglioma.Rmd`, `02_Peak_Calling_MACS2.Rmd`, `SKILLS_BREAKDOWN_AND_RECOMMENDATIONS.md`, `TODO.md`, `CHANGELOG.md`, `README.md` | Calibrated QC thresholds (`nucleosome_signal < 4`), added TSS enrichment distribution exploration, FRiP/blacklist ratios, GeneActivity matrix, 501 bp summit-centered peak standardization (Corces 2018), and project roadmap. |
| `6361bcc` | 2026-10-21 | `process_and_merge_atac.R`, `samples_template.csv`, `submit_multiome_array.sh`, `.gitignore`, `README.md`, `CHANGELOG.md` | Created modular multi-sample `process_and_merge_atac.R` pipeline script, SLURM array runner, sample template, and barcode harmonization logic. |
| `d2ca4bd` | 2026-10-21 | `process_and_merge_atac.R`, `submit_multiome_batch.sh`, `README.md`, `CHANGELOG.md` | Streamlined `process_and_merge_atac.R` to Batch Mode only, structured `process_single_sample()` core logic, and added `gc()` memory cleanup between iterations. |
| `f5f8cd1` | 2026-10-21 | `test_process_and_merge_atac.Rmd`, `README.md`, `CHANGELOG.md` | Added interactive single-sample test notebook `test_process_and_merge_atac.Rmd` reproducing batch pipeline logic step-by-step. |
| `f86a4c2` | 2026-10-21 | `test_process_and_merge_atac.Rmd`, `process_and_merge_atac.R`, `samples_template.csv`, `README.md`, `CHANGELOG.md` | Integrated Azimuth cell-type annotations (`Azimuth_cellType`) into Seurat metadata, 4-panel diagnostic UMAPs, and sample sheets. |
| `7e072af` | 2026-11-08 | `test_process_and_merge_atac.Rmd`, `samples_template.csv`, `README.md`, `CHANGELOG.md` | Updated RNA `.rds` input directory and filenames (`filtered_<sample_id>_RNA.rds`) for `GG001AC`, `GG001IF`, `GG001AMY`, and `GG001TB`. |
| `922e58d` | 2026-12-10 | `03`–`06` `.Rmd`s, `ANALYSIS_REPORT.md`, `CHANGELOG.md`, `TODO.md` | Added Fig. 1e validation (`03`), Dual-Baseline `AtaCNV` (`04`), Wang 2025 reference mapping (`05`), and unintegrated RNA/ATAC batch verification (`06`). |
| *(latest)* | 2026-12-11 | `07_InferCNV_scRNA_Naive_vs_Informed.Rmd`, `08_Ganglioglioma_Neoplastic_RNA_ATAC_Profiling.Rmd`, `ANALYSIS_REPORT.md`, `README.md`, `CHANGELOG.md`, `TODO.md` | Added Naive vs. Informed Dual-Baseline `InferCNV` (`07`), paired RNA+ATAC Ganglioglioma Neoplastic Profiling (`08`), logged CNA-quiet ATAC-CNA verdict in `ANALYSIS_REPORT.md`, and updated full module documentation in `README.md`. |

> **Agent Protocol:** Before every future `git push`, this README's **Git Push & Change Log** and **File Registry** must be updated with the newest modifications.
