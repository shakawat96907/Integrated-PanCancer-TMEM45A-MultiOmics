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

```text
Integrated-PanCancer-TMEM45A-MultiOmics/
├── data/                        # Raw & processed datasets (ignored in Git via .gitignore)
├── scripts/                     # Modular, reproducible R scripts (01 to 08)
│   └── 01_setup_packages.R      # Environment configuration & package verification
├── results/
│   ├── figures_1000dpi/         # Publication-grade 1000 DPI LZW-compressed TIFF figures
│   ├── figures_pdf/             # High-precision vector PDF figure backups
│   └── tables/                  # Statistical summary tables & correlation matrices (CSV)
├── .gitignore                   # Excludes large raw genomic matrices
└── README.md                    # Project documentation & pipeline workflow
```

---

## Analysis Pipeline Modules

| Module | Script Name | Analytical Focus | Output |
| :--- | :--- | :--- | :--- |
| **Phase 1** | `01_setup_packages.R` | CRAN, Bioconductor & `TCGAplot` environment setup | Environment Check |
| **Phase 2** | `02_expression_clinicopathology.R` | Pan-cancer differential expression (TCGA/GTEx), Stage & CPTAC | `Fig 1–2`, `Table 1` |
| **Phase 3** | `03_survival_and_nomogram.R` | 4-endpoint Cox Forest Plot, KM curves, Nomogram & ROC | `Fig 3–4`, `Table 2` |
| **Phase 4** | `04_geo_external_validation.R` | Independent GEO cohort expression & survival validation | `Fig 5`, `Table 3` |
| **Phase 5** | `05_methylation_and_genetics.R` | CpG promoter methylation (`cg07907506`), CNV & mutations | `Fig 6–7`, `Table 4` |
| **Phase 6** | `06_immune_and_immunotherapy.R` | TME infiltration (CIBERSORT/EPIC), Checkpoints & `IMvigor210` | `Fig 8–10`, `Table 5` |
| **Phase 7** | `07_pathway_network_ferroptosis.R` | Hallmark `ssGSEA`, *TMEM189*–Ferroptosis axis & PPI (`>=0.4`) | `Fig 11–12`, `Table 6` |
| **Phase 8** | `08_drug_sensitivity_docking.R` | GDSC/CTRP drug sensitivity & AutoDock Vina binding affinity | `Fig 13`, `Table 7` |

---

## Author & Correspondence

**Md. Shakawat Hossain**  
Department of Biochemistry and Molecular Biology  
Shahjalal University of Science and Technology (SUST), Sylhet-3114, Bangladesh  

* **Email:** shakawathossain96907@gmail.com  
* **Portfolio Website:** [shakawat-hossain.netlify.app](https://shakawat-hossain.netlify.app/)  
* **LinkedIn:** [Md. Shakawat Hossain](https://www.linkedin.com/in/md-shakawat-hossain-372143378/)  
* **GitHub:** [@shakawat96907](https://github.com)  
* **ORCID:** [0009-0008-5050-2275](https://orcid.org)  