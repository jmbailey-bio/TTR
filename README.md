# Multi-Modal Translational Atlas of Transthyretin (TTR) Amyloidosis in the Post–CARDIO-TTRansform Era

Not yet passed internal AI review.

**Author:** Jacob M. Bailey, Independent Researcher (`jacob.michael.bailey@gmail.com`)  
**ORCID:** [0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772)  
**Preprint DOI:** [10.5281/zenodo.24914625](https://doi.org/10.5281/zenodo.24914625)  
**Preprint PDF:** [`TTR_Translational_Atlas_Preprint.pdf`](TTR_Translational_Atlas_Preprint.pdf)

---

## Overview

Anchored to the late-2026 Phase 3 **CARDIO-TTRansform** readout (*N Engl J Med*, online Aug 28 / issue Nov 26, 2026, `PMID:42663301`, NCT04136171; *N* = 1,432 randomized and treated of 1,438 enrolled, 57% baseline stabilizer use, RR 0.89, 95% CI 0.73–1.09, *P* = 0.28) and the atomic-resolution crystal structures of neutral CSF-penetrant TTR stabilizers (`37DK`, `37DN`, `37EF`; *J Med Chem*, online Sep 27 / PDB Oct 7 / issue Oct 8, 2026, `PMID:42917948`), this repository delivers a live-verified, reproducible four-pillar translational analysis of *TTR* (`ENSG00000118271` / `P02766`):

1. **Human Genetics & Sensitivity-Audited Dual-Cohort GEO Transcriptomics (`geo_ttr_genomics_audit.py`):**
   - Live Open Targets v4 (`ENSG00000118271`), UniProt (`P02766`), and exact-allele ClinVar mapping of 11 canonical *TTR* variants across mature and preprotein (+20 aa) HGVS numbering (`I68L` strictly paired with `NM_000371.4:c.262A>T` / `rs121918085` / ClinVar `13446`) (`ttr_genetic_variants.csv`).
   - Human 3-cell-type ATTR-CM fibril bulk RNA-seq (`GSE294021`, `PMID:40619379`, *n* = 36 strictly aligned GSM bulk samples excluding 8 extraneous `_1-2-3` CM columns; 54 pathway + 13 marker = 67 genes) with passage-adjusted fixed-effects OLS and global 15-test BH-FDR, showing passage-consistent endothelial `UPR_ER_Stress` downregulation (Δ*z* = −1.177, OLS *q*<sub>15</sub> = 0.0013, MWU *p* = 0.0091, 3/3 passages) and fibroblast `ECM_Fibrosis` activation (Δ*z* = +0.531, Welch *q*<sub>15</sub> = 0.0345, OLS *p* = 0.0366, 3/3 passages; 0/11 individual ECM genes survive unadjusted Welch FDR), while showing endothelial `Mitochondrial_OXPHOS` is null (MWU *p* = 0.209, OLS *p* = 0.174).
   - Independent CDR-adjusted re-audit of human iPSC hepatocyte scRNA-seq (`GSE153541`, `PMID:32735824`, *n* = 464/760 QC-passing HLCs from *n* = 1 biological clone pair): raw `TTR`–`UPR_ER_Stress` Spearman coupling (UNCOR +0.659 vs. COR +0.284; Fisher *z* = 5.28, *p* = 1.31 × 10<sup>−7</sup>) attenuates upon `ngenes` partial Spearman adjustment to +0.303 vs. +0.216 (*p* = 0.321, NS) (`geo_ttr_audit_results.csv`).

2. **Live 2026 OpenFDA FAERS Forensics & Programmatic FDA SPL Label Audit (`faers_ttr_analysis.py`):**
   - Covers all 5 marketed TTR therapies (23,957 drug-cohort reports; 23,394 unique) plus discontinued `inotersen` (25,773 six-drug cohort reports; 25,057 unique; OpenFDA `last_updated 2026-10-28`, total 21,054,159 reports), documenting `openfda.generic_name` undercounting (`acoramidis` 50.0%, `eplontersen` 68.0%, `inotersen` 100.0%) and reporting-structure asymmetry (`reporttype=2` solicited/study 68.7%–73.9% for vutrisiran/eplontersen vs. 11.5%–23.9% for stabilizers; 49.2% non-serious acoramidis vs. 19.6% global / 12.6% ATTR-CM tafamidis).
   - Quantifies hepatic silencer vitamin A/ocular disproportionality globally (`COMP_VITAMIN_A_LAB` OR 185.56) and in ATTR-CM (`COMP_OCULAR_RETINOL` OR 1.96, *p* = 0.021), while showing global `tafamidis + silencer` (*N* = 484) vs. strict tafamidis monotherapy (*N* = 16,221; OR 4.76, *p* = 6.31 × 10<sup>−7</sup>) is statistically inconclusive regarding added risk or synergy within ATTR-CM (OR 1.72, *p* = 0.427), vs. strict single-silencer monotherapy (155/5,797; OR 1.33, 95% CI 0.80–2.21, *p* = 0.308), and vs. any marketed silencer excluding stabilizers (159/5,845; OR 1.30, *p* = 0.312), and showing unstratified global CNS OR 1.23 attenuates to non-significance in both ATTR-CM (OR 1.21, *p* = 0.350) and hATTR-PN (OR 0.98, *p* = 0.892).
   - Uses full-union queries and a pure non-BCRP statin comparator (`simvastatin`/`pravastatin`/`lovastatin`, excluding BCRP substrates `pitavastatin`/`fluvastatin`) to confirm **tafamidis × BCRP statin rhabdomyolysis** (`tafamidis + rosuvastatin` excl.: 4.95% [27/546] pure rhabdomyolysis vs. 0.00% [0/332] pure non-BCRP, OR 35.20, *p* = 2.48 × 10<sup>−6</sup>; 8.42% [46/546] myopathy; 93.1% [27/29] confounder-free; `tafamidis + atorvastatin` excl.: 5.50% [51/927], *p* = 2.43 × 10<sup>−7</sup>; 0/103 and 0/197 on pooled non-tafamidis TTR drugs + rosuvastatin/atorvastatin; null DOAC bleeding controls), plus an early hypothesis-generating `acoramidis + warfarin` INR signal (28.57% [4/14] vs. 1.91% [5/262], *p* = 4.59 × 10<sup>−4</sup>; 0/14 bleeding, *p* = 1.00).
   - Audits acoramidis renal reporting against Attruby Sec. 6.1/12.3 and Testani et al. (`PMID:42389794`, reversible Day-28 eGFR dip with proposed possible hemodynamic mechanism): ATTR-CM `BLOOD CREATININE INCREASED` OR 9.57 (0/39 mortality; 46.2% [18/39] report-deduplicated `actiondrug=1` withdrawal), null ATTR-CM `RENAL FAILURE` (OR 1.44, PR 1.43, *p* = 0.348), and cross-month clustering flagging a 23-report plausible Belgian AKI duplicate cluster (62 → 32 inferred patient clusters; ATTR-CM AKI OR 8.76 → 5.92 BE-collapsed / 5.04 all-cluster collapsed) (`faers_ttr_results.csv`, `faers_ttr_ddi_statins.csv`, `faers_ttr_label_audit.csv`).

3. **3D Homotetramer Coordinate Ablation & Polar vs. Heavy-Atom Anchor Audit (`pdb_ttr_structure_sasa.py`):**
   - Exposes incomplete dimeric (`37DN`, `37EF`, `9RY5`) or split `Ser117 A1–A2` (41.0–41.3 Å) RCSB `Assembly 1` annotations in 5 of 6 audited 2026 TTR PDB entries; reconstructs exact `P 21 21 2` 4-chain homotetramers (`Ser117 A1–A2 Cα` 8.50–9.75 Å, min inter-dimer Cα 4.53–4.65 Å) across all 8 structures (`3TCT`, `4HIQ`, `9S94`, `9S95`, `37DK`, `37DN`, `37EF`, `9RY5`).
   - Quantifies +33.6 to +44.3 percentage points (`pp`) partner-dimer steric occlusion (89.6%–96.4% static burial) and separates bilateral polar `N`/`O` Ser117 H-bonds (`4HIQ`, `37DK`/`37DN`/`37EF`: 2.66–2.86 Å), primary-conformer unilateral polar `O26` H-bonding in UCL `9RY5` (`2.71 Å`; host polar `O18` `4.12 Å`, whereas equally occupied host altloc B places `O18` at `3.08 Å` with joint occupancy unresolved), and non-polar chlorine contacts in tafamidis (`3TCT`/`9S94`/`9S95`: polar `N`/`O` > 8.0 Å) (`ttr_pdb_sasa_summary.csv`, `ttr_pdb_atom_sasa.csv`, `ttr_pdb_pocket_residues.csv`).

4. **RDKit 2010 Wager CNS MPO v1 Charge-Trap Audit & Achiral SASA-Anchored Analogs (`validate_ttr_cns_stabilizers_rdkit.py`):**
   - Fetches official RCSB CCD canonical SMILES live and programmatically validates six achiral (`n_chiral_centers = 0`), zero-alert (0 PAINS, 0 Brenk), buried-core-intact (`rdFMCS` verified) neutral analogs strictly anchored to `SASA_tetramer ≥ 9.0 Å²` exit atoms (`TTR-CNS-1`–`TTR-CNS-6`), reaching *in silico* 2010 Wager CNS MPO v1 scores of **5.55/6** (`TTR-CNS-4`, `37DN:C21`) and **5.54/6** (`TTR-CNS-6`, `37EF:C21`) (`ttr_cns_stabilizer_candidates.csv`).

---

## Reproducing All Analyses

```bash
# 1. Verify hardened OpenFDA HTTP 404/200/400/500/503 and cache-schema validation branches
python3 faers_ttr_analysis.py --self-test

# 2. Run empirical pipelines (Python 3.12+, scipy, numpy, pandas, gemmi, rdkit, matplotlib, pillow, markdown, certifi)
python3 faers_ttr_analysis.py
python3 pdb_ttr_structure_sasa.py
python3 validate_ttr_cns_stabilizers_rdkit.py
python3 geo_ttr_genomics_audit.py

# 3. Regenerate 300-DPI figures strictly from tracked CSVs & compile PDF
python3 make_ttr_figures.py
python3 build_pdf.py
```

## License

MIT License — see [`LICENSE`](LICENSE).
