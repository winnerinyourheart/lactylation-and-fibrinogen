# Lactylation and fibrinogen

Code and derived data for the study:

**"Fifty lysine lactylation sites on human fibrinogen: K151 lactylation weakens an interfacial charge pair"** (manuscript in preparation; Protein Science submission).

The study integrates: (i) curation of human lysine lactylation (Kla) sites across 57 coagulation-related genes from the Kla.APP atlas, (ii) mapping of sites onto the human fibrinogen crystal structure (PDB 3GHG), (iii) three independent 100 ns all-atom molecular dynamics trajectories per system (wild type, K151Kla, K146Kla), and (iv) an observational association study of lactate and fibrinogen in MIMIC-IV (n = 10,701) and eICU-CRD (n = 1,212).

---

## Repository layout

```
figure_code/                 Scripts that generate Figures 1–5
  fig1_study_design.py       Figure 1 (schematic; no data input)
  fig2_structural_context.py Figure 2 (data/atlas/kla_structure_analysis.csv)
  fig3_molecular_dynamics.py Figure 3 (data/md/*)
  fig4_clinical_mimic.py     Figure 4 (requires local MIMIC-IV derived CSV; see below)
  fig5_two_cohorts.py        Figure 5 (requires local MIMIC-IV/eICU-CRD derived CSVs)
  _fig_md.py                 Helper for the structural snapshot in Figure 3F
md_protocol/                 Molecular dynamics setup, simulation, and analysis scripts
  _md_prod100_rep.py         Production MD (OpenMM), one 100 ns replica
  _md_metrics_rep.py         RMSD, RMSF, radius of gyration, SASA, contact occupancy
  _interaction_rep.py        Side-chain Coulomb/LJ energies and residue-level MM/GBSA
  _pca_fel_rep.py            Pooled-replica PCA and free-energy landscapes
  _replica_stats.py          Replica-level aggregation and hypothesis tests
  _fig_md_rep.py             Original six-panel Figure 3 script (pre-typesetting)
  params/kla_residue_template.xml   Lactyl-lysine residue parameters
  restraints/*.txt           Terminal backbone restraint atom indices (72 atoms/system)
data/atlas/                  Curated site tables (public data; no restricted access)
data/md/                     Per-replica summary metrics, time series, interaction energies,
                             pooled PCA projections, and replica-level statistics
data/clinical/               Aggregate clinical summary values only (no patient-level data)
figures/                     Final Figure 1–5 PNGs (300 dpi)
```

---

## Data access and restrictions

- **Kla.APP**: http://modinfor.com/Kla.APP/ (public). The complete lists of the 50 fibrinogen Kla sites and the 57-gene counts are in `data/atlas/Supplementary_Table_S1_gene_level.csv` and `data/atlas/Supplementary_Table_S2_fibrinogen_sites.csv`. Site-level structural metrics are in `data/atlas/kla_structure_analysis.csv`.
- **PDB 3GHG** (human fibrinogen crystal structure) and **UniProt** sequences are public.
- **ProteomeXchange** datasets PXD037371, PXD033146 and PXD046800 (iProX IPX0007500000) are public.
- **MIMIC-IV v3.0** and **eICU-CRD v2.0** are available from PhysioNet to credentialed users who complete the required training and data-use agreements: https://physionet.org. **Patient-level data are not redistributed in this repository.** Consequently, `fig4_clinical_mimic.py` and `fig5_two_cohorts.py` require local copies of `cohort_analysis2.csv`, `cohort_v4.csv` and `eicu_cohort.csv` with the columns used in the scripts. Only aggregate values are included in `data/clinical/`.
- **MD trajectories** (3 systems × 3 replicas × 100 ns; protein-only DCD, ~350 MB each) are not stored in git; derived per-replica time series, interaction energies and analysis outputs are provided in `data/md/`. The full trajectories can be obtained from the corresponding author.

---

## Molecular dynamics protocol (summary)

- **System**: coiled-coil module of PDB 3GHG (FGA 121–199, FGB 149–201, FGG 95–142 in PDB author numbering; 180 residues; 76,010–76,016 atoms including solvent).
- **Constructs**: wild type, K151Kla, K146Kla (site-specificity control).
- **Force field**: amber14SB; TIP3P-FB water; 150 mM NaCl; lactyl-lysine parameters from Huang et al. (2026) with backbone charges from ff14SB and AM1-BCC side-chain charges scaled to a net-neutral residue.
- **Simulation**: OpenMM 8.6.1, LangevinMiddleIntegrator, 310 K, 1 bar (Monte Carlo barostat), 2 fs step, PME 1.0 nm, LJ 1.0 nm, coordinates saved every 10 ps.
- **Terminal restraints**: backbone atoms of three residues at each of the six truncation ends restrained to equilibrated positions (2.0 kcal mol⁻¹ Å⁻²); interface unrestrained.
- **Replicas**: 3 independent 100 ns trajectories per system from the same equilibrated coordinates with independent initial velocities (velocities assigned at 310 K). Seeds for replicas 2 and 3: wild type 20261416/20261516; K151Kla 20261417/20261517; K146Kla 20261418/20261518. Replica 1 used the default (non-fixed) initialisation of the original protocol.
- **Analysis window**: 10–100 ns of each trajectory (900 frames per replica at 10-fold striding; 2,700 frames per system).
- **Statistics**: values are means ± SD across the three independent trajectories (each trajectory contributes one value); between-system comparisons use Welch's t-test with 95% CI and an exact two-sided permutation test over the 20 partitions of six values into two groups of three. Frame-level tests (moving-block bootstrap, Mann–Whitney, Cliff's delta) are descriptive only.

The unrestrained runs reported as a sensitivity analysis (Supplementary Table S3 of the manuscript) were single 100 ns trajectories per system and are not counted as replicas.

---

## Reproducing the figures

Python 3.12 with the packages in `requirements.txt`.

```bash
# Figures 1, 2, 4, 5
export LAC_RESULTS="/path/to/lactylation_only_20261101/results"   # folder with results CSVs
python figure_code/fig1_study_design.py
python figure_code/fig2_structural_context.py
python figure_code/fig4_clinical_mimic.py     # needs local cohort_analysis2.csv
python figure_code/fig5_two_cohorts.py        # needs local cohort_v4.csv, eicu_cohort.csv

# Figure 3 (reads md_simulation/systems/{md_metrics,interaction,pca})
export MD_DIR="/path/to/md_simulation"
python figure_code/fig3_molecular_dynamics.py
```

The scripts write `Figure_1.png` … `Figure_5.png` into `Figures/` (created if absent). For this repository, `data/md/` contains the same per-replica files expected under `md_simulation/systems/{md_metrics,interaction,pca}`; point `MD_DIR` to a folder with that structure. Figure 3F (structural snapshot) additionally needs the full trajectories; without them panels A–E are still produced and panel F is left blank with a note.

To regenerate the replica statistics table from the per-replica outputs:

```bash
python md_protocol/_replica_stats.py
```

Paths in `md_protocol` are configured for the original working directory (`G:\lactylation_coagulation_mr\md_simulation`); adjust the `ROOT`/`MD` constants at the top of each script if you move the data.

---

## Key results (replica-level, mean ± SD of three trajectories)

| Metric (10–100 ns) | WT | K151Kla | K146Kla |
|---|---|---|---|
| K151 NZ–D165 contact occupancy ≤ 4 Å (%) | 42.1 ± 4.0 | 12.7 ± 4.6 | 31.5 ± 16.4 |
| Occupancy ≤ 3.5 Å (%) | 41.4 ± 3.9 | 5.5 ± 2.6 | 30.7 ± 16.2 |
| E_elec(K151–D165) (kJ mol⁻¹) | −268 ± 9 | −19 ± 6 | −253 ± 36 |
| MM/GBSA ΔG151 (kJ mol⁻¹) | −27.7 ± 1.3 | −47.2 ± 2.6 | −27.6 ± 2.2 |

- WT vs K151Kla: occupancy difference −29.4 percentage points (95% CI −39.3 to −19.5; Welch p = 1.2×10⁻³); E_elec difference +250 kJ mol⁻¹ (95% CI 230 to 269; p = 1.0×10⁻⁵); MM/GBSA p = 0.0016.
- WT vs K146Kla: occupancy p = 0.38; E_elec p = 0.54; MM/GBSA p = 0.93.
- All three K151Kla replicas had lower occupancy than all three WT replicas.

---

## License

MIT (see `LICENSE`).

## Contact

Jingye Pan, Department of Intensive Care Medicine, The First Affiliated Hospital of Wenzhou Medical University, Wenzhou, Zhejiang, China. Email: wmupanjingye@126.com. ORCID: 0000-0002-2367-1275.
