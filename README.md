# Integrated Pan-Cancer Multi-Omics Analysis of *TMEM45A*

## Overview
A fully reproducible, terminal-driven pan-cancer multi-omics bioinformatics pipeline investigating the oncogenic, prognostic, epigenetic, immunological, and pharmacogenomic landscape of **Transmembrane Protein 45A (*TMEM45A*)** across 33 human malignancies.

### Key Scientific Novelties
1. **Clinical Prognostic Nomogram & Time-Dependent ROC:** Multi-endpoint survival profiling (`OS`, `DSS`, `DFI`, `PFI`) integrated with clinical nomogram modeling and calibration curves.
2. **Independent External Validation:** Cross-cohort validation using independent NCBI GEO datasets (`KIRC`, `STAD`) alongside single-cell RNA-seq resolution.
3. **Immunotherapy Response Prediction:** Direct evaluation of *TMEM45A* in anti-PD-L1 clinical trial cohorts (`IMvigor210`) and TIDE immune exclusion scoring.
4. ***TMEM45A–TMEM189–Ferroptosis* Axis:** Mechanistic interrogation linking *TMEM45A* to plasmalogen biosynthesis (*TMEM189*) and ferroptosis resistance pathways via `ssGSEA` and stringent PPI (`Score >= 0.400`).
5. **Pharmacogenomics & 3D Molecular Docking:** Drug sensitivity profiling (`GDSC`/`CTRP`) validated via structural molecular docking (`Docetaxel` & `Vorinostat`).

---

## Repository Structure
- `data/` : Raw & processed datasets (ignored in Git via `.gitignore`)
- `scripts/` : Modular, reproducible R scripts (`01` to `08`)
- `results/main_figures_1000dpi/` & `results/supp_figures_1000dpi/` : Publication-grade 1000 DPI LZW TIFF figures
- `results/main_figures_pdf/` & `results/supp_figures_pdf/` : Vector PDF backups
- `results/main_tables/` & `results/supp_tables/` : Main and supplementary statistical tables (CSV)

---

## Analysis Pipeline & Exact Deliverables

| Module | Script Name | Analytical Focus | Output Deliverables |
| :--- | :--- | :--- | :--- |
| **Phase 1** | `01_setup_packages.R` | CRAN, Bioconductor & `TCGAplot` environment setup | Environment Check |
| **Phase 2** | `02_expression_clinicopathology.R` | Pan-cancer expression (TCGA/GTEx), Stage & CPTAC | `Fig 2`, `Fig S1`, `Table 1`, `Table S1` |
| **Phase 3** | `03_survival_and_nomogram.R` | 4-endpoint Cox Forest Plot, KM curves, Nomogram & ROC | `Fig 3`, `Fig S2`, `Table 2` |
| **Phase 4** | `04_geo_external_validation.R` | Independent GEO cohorts (`KIRC`/`STAD`) & scRNA-seq | `Fig 4`, `Fig S3`, `Table S2` |
| **Phase 5** | `05_methylation_and_genetics.R` | CpG methylation (`cg07907506`), CNV & mutations | `Fig 5`, `Fig S3`, `Table S3` |
| **Phase 6** | `06_immune_and_immunotherapy.R` | TME (CIBERSORT/EPIC), Checkpoints, TMB/MSI & `IMvigor210` | `Fig 6–8`, `Fig S4`, `Table S4` |
| **Phase 7** | `07_pathway_network_ferroptosis.R` | Hallmark `ssGSEA`, *TMEM189*–Ferroptosis & PPI (`>=0.4`) | `Fig 9–10`, `Fig S5`, `Table S5–S6` |
| **Phase 8** | `08_drug_sensitivity_docking.R` | GDSC/CTRP sensitivity & AutoDock Vina 3D docking | `Fig 11`, `Fig S5`, `Table 3` |

> **Note on Schematics & Totals:** `Fig 1` (Study Workflow) and `Fig 12` (Mechanistic Model) are vector schematics created separately, completing **12 Main Figures**, **3 Main Tables**, **5 Supplementary Figures**, and **6 Supplementary Tables**.

---

## Author & Correspondence

**Md. Shakawat Hossain**  
Department of Biochemistry and Molecular Biology  
Shahjalal University of Science and Technology (SUST), Sylhet-3114, Bangladesh  

[Email](mailto:shakawathossain96907@gmail.com) | [Portfolio Website](https://shakawat-hossain.netlify.app/) | [LinkedIn](https://www.linkedin.com/in/md-shakawat-hossain-372143378/) | [GitHub](https://github.com/shakawat96907) | [ORCID](https://orcid.org/0009-0008-5050-2275)