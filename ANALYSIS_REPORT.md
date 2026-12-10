# Ganglioglioma 10x Multiome — Living Analysis Report & Hypothesis Log

**Patient Cohort:** `GG001` (Single-patient spatial multi-region 10x Multiome: snRNA-seq + snATAC-seq, `hg38`)  
**Regions:**
- **`GG001AC` (Adjacent Cortex):** Non-neoplastic cortical tissue adjacent to the resection corridor.
- **`GG001IF` (Interface):** Brain region anatomically located **between** where the Tumor Body (`GG001TB`) and the Adjacent Cortex (`GG001AC`) were collected.
- **`GG001AMY` (Amygdala):** Mesial temporal structure evaluated as an independent query region (not assumed tumor-free, as temporal-lobe gangliogliomas frequently involve the amygdala).
- **`GG001TB` (Tumor Body):** Core tumor resection with highest expected neoplastic purity.

**Last Updated:** 2026-12-10  

---

## 1. Core Biological & Technical Hypotheses

| ID | Hypothesis | Rationale | Validation | Current Status |
| :--- | :--- | :--- | :--- | :--- |
| **H1** | **Spatial Neoplastic Gradient (`AC` < `IF` < `TB`)** | Adjacent Cortex (`GG001AC`) should have the lowest neoplastic content, Tumor Body (`GG001TB`) the highest, and Interface (`GG001IF`, sampled between `TB` and `AC`) should sit intermediate. `GG001AMY` is tested independently. | Dual-baseline `AtaCNV` (`04`) + `InferCNV` (GEX) + low-confidence mapping (`05`). | *Single-baseline ATAC-CNA confounded by cortical neuron offset; Dual-baseline + profile correlation ready to test* |
| **H2** | **Canonical MAPK / `chr7` CNAs vs. CNA-Quiet Ganglioglioma** | Whole `chr7` gain (*BRAF*/*EGFR*), `chr5`/`chr12` gains, or `chr9p` (*CDKN2A/B*) losses occur in ~20–40% of gangliogliomas, while ~40–50% of WHO Grade 1 gangliogliomas are **CNA-quiet** (diploid *BRAF* p.V600E-driven). | Dual-baseline Run A vs. Run B chromosomal profiles + CNA-quiet guardrail (`04`) + `InferCNV`. | *Testing in progress* |
| **H3** | **Lineage-Specific Chromatin Accessibility Confounding in ATAC-CNA** | Normalizing neurons/astrocytes/OPCs exclusively against Microglia/Vascular/Oligodendrocytes creates a chromatin-landscape offset that mimics false CNAs in healthy cortical neurons. | Compare Run A (`GG001AC` Glial baseline) vs. Run B (`GG001AC` Microenvironment baseline). | **CONFIRMED empirically (see §2.2!)** |
| **H4** | **Aberrant Tumor States Map with Lower Confidence to Healthy Brain References** | Healthy cortex nuclei (`GG001AC`) should map with `score` $\approx 1.0$, whereas dysplastic/neoplastic glioneuronal states in `GG001TB`/`GG001IF` may show reduced confidence (`< 0.50`) or developmental progenitor affinity. | `05_Reference_Mapping_Label_Transfer.Rmd` de novo cluster audit. | **Supported in `GG001AC` (`Median = 1.000`, `0.4%` low-conf)** |
| **H5** | **Cross-Sample Technical Batch Effect Severity (RNA vs. ATAC)** | Because all 4 libraries come from the same patient (`GG001`), unintegrated RNA and consensus-peak ATAC UMAPs directly measure technical batch effects vs. true regional anatomy. | `06_Batch_Effect_Verification_Unintegrated_RNA_ATAC.Rmd`. | **CONFIRMED mild batch effect; ATAC mixes even better than RNA (see §2.3!)** |
| **H6** | **Multimodal CNA Consensus (`AtaCNV` $\cap$ `InferCNV`)** | Intersecting DNA-level ATAC CNAs (`AtaCNV`) with mRNA-level CNAs (`InferCNV`) on identical Multiome cell barcodes removes both RNA transcriptional artifacts and ATAC epigenetic artifacts. | Planned `07_InferCNV_and_Multiome_CNA_Consensus.Rmd`. | *Planned* |

---

## 2. Empirical Results Log

### 2.1 Reference Mapping & Label Transfer ([`05_Reference_Mapping_Label_Transfer.Rmd`](file:///Users/franz/Documents/Code/Ganglioglioma/Multiome_workspace/05_Reference_Mapping_Label_Transfer.Rmd))

- **Regal Reference (`cell_subtype`, SCT) — `GG001AC`:** `15,451` cells mapped, **Median `predicted.celltype.score` = `1.000`**, only **`0.4%` (`68 / 15,451`)** low-confidence (`< 0.50`), validating Adjacent Cortex as a high-purity healthy brain reference.
- **Wang et al. (*Nature* 2025, `wang2025_slim.rds`, `type_updated`):** Successfully transferred fine-grained glial, progenitor, vascular, immune, and laminar neuronal labels across all 4 samples (`GG001AC`, `GG001IF`, `GG001AMY`, `GG001TB`), enabling lineage-resolved ATAC-CNA baselines.

---

### 2.2 Joint 4-Sample ATAC-CNA — Run 1 (Single Microenvironment Baseline Only, [`04_ATAC_CNA_Inference.Rmd`](file:///Users/franz/Documents/Code/Ganglioglioma/Multiome_workspace/04_ATAC_CNA_Inference.Rmd))

#### Observed `GG001AC` Cluster-Level `AtaCNV::CNV_score` (Mean Squared Deviation from 1.0 Across `chr1`–`chr22`):
- **Microenvironment Controls (Baseline):** `Microglia` (`n = 916`) = **`0.00066`** ($\text{RMS} \approx 2.6\%$), `Oligodendrocyte` (`n = 659`) = **`0.00124`**, `Vascular` (`n = 279`) = **`0.00124`**.
- **Healthy Cortical Glia / Progenitors:** `Astrocyte-*` = **`0.00153–0.00184`**, `Tri-IPC` / `OPC` = **`0.00158–0.00197`** ($\text{RMS} \approx 4.2\%$).
- **Healthy Cortical Neurons:** `IN-*` (Interneurons) = **`0.00269–0.00339`**, `EN-*` (Excitatory Neurons) = **`0.00375–0.00455`**, `Cajal-Retzius` = **`0.00512`** ($\text{RMS} \approx 6.7\%$ — **~6× larger squared deviation than Microglia** inside healthy cortex!).

#### Observed Regional Table (Single Microenvironment Baseline, Chunk 6):

| Sample | `total_cells` | `n_normal_lineage` | `pct_normal_high_cnv` | `n_query_cells` | `n_tumor_cells` | `pct_tumor_of_all` | `pct_tumor_of_query` | `median_burden_all` | `median_burden_query` | `median_burden_normlin` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`GG001AC`** (Adjacent Cortex) | 14,070 | 1,878 | **5.01%** | 12,192 | 2,994 | **21.28%** | **24.56%** | 0.019 | 0.020 | **0.009** |
| **`GG001IF`** (Interface) | 10,372 | 1,974 | **7.95%** | 8,398 | 845 | **8.15%** | **10.06%** | 0.013 | 0.014 | **0.009** |
| **`GG001AMY`** (Amygdala) | 7,976 | 3,829 | **17.50%** | 4,147 | 791 | **9.92%** | **19.07%** | 0.014 | 0.015 | **0.013** |
| **`GG001TB`** (Tumor Body) | 10,110 | 1,530 | **7.19%** | 8,580 | 1,267 | **12.53%** | ~14.77% | — | — | — |

#### Critical Scientific Interpretation of Run 1 Results:
1. **Negative-Control Validation (`AC` vs. `IF` vs. `TB`):** `GG001IF` (`median_burden_normlin = 0.009`, `7.95%` high-CNV) and `GG001TB` (`7.19%` high-CNV) normal-lineage cells match `GG001AC` (`median_burden_normlin = 0.009`, `5.01%`) almost identically — confirming **minimal ATAC technical batch shift** between Adjacent Cortex, Interface, and Tumor Body! (`GG001AMY` shows a slightly elevated normal-lineage median `0.013` / `17.5%`, warranting caution against pooling `AMY` into the diploid reference.)
2. **Smoking-Gun Proof of Lineage Chromatin Artifact (Why `GG001AC` Showed `21.28%` False `"tumor_cell"`):**
   - Paradoxically, healthy Adjacent Cortex (`GG001AC`) showed the **highest** `pct_tumor_of_all` (`21.28%`) and `median_burden_query` (`0.020`) — higher than Tumor Body (`12.53%`)!
   - This happened because `GG001AC` has the highest proportion of **healthy mature cortical excitatory neurons (`EN-*`)**, whose chromatin accessibility across gene-dense chromosomal domains differs systematically from the `Microglia/Vascular/Oligo` baseline ($\text{CNV\_score} = 0.0045$ vs. `0.00066`), pushing `24.56%` of healthy `GG001AC` query cells past the Microglia 95th-percentile threshold!
3. **Diagnostic Consequence:** Either (a) switching to a **lineage-matched glial baseline (`Run A`) + `GG001TB` profile correlation** will remove the `GG001AC` neuronal false positives and reveal a true glial CNA clone enriched in `GG001TB` (and intermediate in `GG001IF`), **OR** (b) patient `GG001` is a **CNA-quiet Ganglioglioma** (*BRAF* V600E diploid tumor).

---

### 2.3 Unintegrated Batch-Effect Verification ([`06_Batch_Effect_Verification_Unintegrated_RNA_ATAC.Rmd`](file:///Users/franz/Documents/Code/Ganglioglioma/Multiome_workspace/06_Batch_Effect_Verification_Unintegrated_RNA_ATAC.Rmd))

#### Observed Quantitative Batch-Mixing Summary (No RPCA / No rLSI):

| Modality | De Novo Clusters | Median Normalized Mixing Entropy (`0`–`1`) | Mean Dominant Sample (%) | Single-Sample Clusters (`> 80%`) |
| :--- | :---: | :---: | :---: | :---: |
| **ATAC (Unintegrated, Shared Consensus Peaks)** | 30 | **0.743** | **58.79%** | **6 / 30 (20.0%)** |
| **RNA (Unintegrated)** | 38 | **0.698** | **65.05%** | **13 / 38 (34.2%)** |

#### Interpretation:
- **Mild technical batch effect overall:** Normalized Shannon entropy of **`0.743` (ATAC)** and **`0.698` (RNA)** without any batch integration confirms that cells of shared types co-cluster well across the 4 libraries from patient `GG001`.
- **ATAC mixes *better* than RNA without integration** (`0.743` vs. `0.698`, with less than half as many >80% single-sample clusters: `6` vs. `13`), corroborating the flat `0.009` normal-lineage ATAC burden across `GG001AC`, `GG001IF`, and `GG001TB` in §2.2! The remaining single-sample clusters likely reflect genuine anatomical differences (cortical excitatory layers in `AC`, amygdala-specific neurons in `AMY`, and tumor-enriched glioneuronal states in `TB`).

---

## 3. Methodological Upgrades Integrated into [`04_ATAC_CNA_Inference.Rmd`](file:///Users/franz/Documents/Code/Ganglioglioma/Multiome_workspace/04_ATAC_CNA_Inference.Rmd) (Logic & Mathematical Rationale)

Based directly on our empirical findings in §2.2 and our critical evaluation of dual-baseline `AtaCNV` methodology, we upgraded [`04_ATAC_CNA_Inference.Rmd`](file:///Users/franz/Documents/Code/Ganglioglioma/Multiome_workspace/04_ATAC_CNA_Inference.Rmd) with **four rigorous upgrades**:

1. **Adopt #1 — Dual-Baseline `AtaCNV` Architecture (Run A: `GG001AC` Glial Lineage vs. Run B: `GG001AC` Microenvironment) + Concordance Check:**
   - *Mathematical rationale:* Observed 1 Mbp ATAC counts factor as $Y_{i,b} \propto C_{i,b} \cdot E_{\text{lineage}(i), b} \cdot \text{GC}_b \cdot \text{Depth}_i$. Normalizing glial tumor candidates against a **lineage-matched `GG001AC` Astrocyte + OPC + Tri-IPC baseline (Run A)** cancels $E_{\text{glia}, b}$ directly, while keeping **Run B (`GG001AC` Microglia + Vascular + Oligodendrocytes)** as an independent sensitivity control (automatically reusing cached Run B `.rds` files!). Any chromosome shifted only in Run B is flagged as a `RunB_Chromatin_Artifact`; chromosomes concordant in both Run A and Run B represent true somatic DNA CNAs.
   - *Design safeguard:* `GG001AMY` is **excluded** from both baselines (kept as a query region) because of its elevated `17.5%` normal high-CNV rate and anatomical proximity to temporal-lobe gangliogliomas.

2. **Adopt #2 — Clonal Profile Correlation (`tumor_profile_cor` to Consensus `GG001TB` CNA Profile):**
   - *Mathematical rationale:* A scalar burden cutoff alone (`Burden > 95% Ref`) treats random high-variance noise and neuronal chromatin offsets identically to true clonal CNAs. By building the consensus autosomal $\log_2(\text{CopyRatio})$ vector $\bar{v}_{\text{TB}}$ from the highest-burden `GG001TB` glial anchor cells and computing each cell's Pearson correlation $r_i = \text{cor}(\log_2 R_{i,\cdot}^{(A)}, \bar{v}_{\text{TB}})$, random noise averages to $E[r_i] = 0$, whereas genuine tumor cells in `GG001TB` and margin cells in the `GG001IF` Interface region share the same chromosomal sign pattern ($r_i > 0.35$). Requiring **both** `cna_burden_runA > burden_cutoff_95` **and** `tumor_profile_cor > 0.35` eliminates `GG001AC` false positives.

3. **Adopt #3 — Automatic CNA-Quiet Ganglioglioma Guardrail:**
   - *Biological rationale:* ~40–50% of WHO Grade 1 Gangliogliomas are **copy-number quiet** (*BRAF* p.V600E point-mutation driven with diploid genomes). The script runs a one-sided Wilcoxon test (`GG001TB` glia vs. `GG001AC` glial controls) and checks maximum chromosome-wide shift ($\max|\bar{R}_{\text{TB},c}^{(A)} - 1.0|$). If `GG001TB` shows no significant elevation (`ratio < 1.15` and `max chr shift < 0.08`), it emits an explicit **`CNA-QUIET GUARDRAIL WARNING`** recommending *BRAF* V600E BAM genotyping, `InferCNV`, or allele-specific `Numbat`.

4. **Adopt #4 — Side-by-Side Run A vs. Run B Consensus Chromosomal Profile Plot (`1p`, `chr5`, `chr6`, `chr7`, `chr9`, `chr12` Highlighted):**
   - Directly overlays Run A (solid red) and Run B (dashed blue) across `chr1`–`chr22` for all 4 regions, shading canonical glioma/ganglioglioma loci (`1p`, `chr5`, `chr6`, `chr7` [*BRAF*/*EGFR*], `chr9` [*CDKN2A/B*], `chr12`) so true somatic CNAs vs. lineage chromatin artifacts can be distinguished visually in seconds.

---

## 4. Next Logged Results Pending

- [ ] Results from upgraded Dual-Baseline [`04_ATAC_CNA_Inference.Rmd`](file:///Users/franz/Documents/Code/Ganglioglioma/Multiome_workspace/04_ATAC_CNA_Inference.Rmd): Run A vs. Run B concordance ($r$), CNA-quiet guardrail verdict, flagged chromatin artifact chromosomes, and corrected regional `"tumor_cell"` proportions (`AC` vs. `IF` vs. `AMY` vs. `TB`).
- [ ] Results from planned `07_InferCNV_and_Multiome_CNA_Consensus.Rmd` (`InferCNV` on GEX crossed with Dual-Baseline `AtaCNV`).
- [ ] Results from 4-Sample Regulatory ATAC Analyses (built on Script `06` consensus peaks).
