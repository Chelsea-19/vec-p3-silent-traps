# VEC Silent Score-Killers (`vec-p3-silent-traps`)

**[中文文档 (Chinese Guide) →](./README.zh-CN.md)**

A lightweight, read-only pre-submission diagnostic CLI and synthetic walkthrough for the **Virtual Embryo Challenge (NeurIPS 2026)**.

In Phase 3 (P3), each team only gets **2 official submissions per test subtask across the entire final phase**. Standard format checks verify matrix shape, gene names, and non-negativity—but they intentionally tell you nothing about **silent structural and biological traps** that pass format validation while costing **10–30+ leaderboard points** (or triggering cell-limit rejections).

`vec_trap_check.py` catches **four specific VEC score-killers** locally in seconds using streaming `h5py` (`<200 MB` RAM, zero competition data bundled):

---

## The Four Silent Traps Covered

### 1. Cryosection Z-Ordering & Prefix-Slice Truncation (`T2` & `T3` 3D MERFISH)
- **What goes wrong**: Released 3D MERFISH `.h5ad` files store cells ordered section-by-section along the physical cryosection axis (`|lag-1 autocorrelation| > 0.90`). Taking `adata[:k]`, or sorting sampled indices `idx = np.sort(rng.choice(...))` and then fitting PCA / Optimal Transport on `X[idx[:8000]]`, truncates one anatomical half of the embryo/organ.
- **Why it is insidious**: Expression marginals (`MMD`, `DES`, `DCS`), tissue scale (`TSR`), and even within-cloud pairwise distances (`d2_shape`) can still score `65–95`, while canonical $16^3$ voxel **`occupancy_dice` collapses from `~95` down to `2–10` skill**!
- **What `vec_trap_check.py` checks**: Row-index spatial lag-1 autocorrelation per axis, planar/slab aspect collapse, nearly tied principal singular values (`s2 ≈ s3` where 4-flip canonicalization swaps axes and 24-rotation `SO(3)` registration is required), and canonical $16^3$ proper-rotation `occupancy_dice` against a reference stage.

### 2. Cross-Stage Dissection Field-of-View (FOV) & Lumen-RBC Modality Dilution (`T1` & `T2 Heart`)
- **What goes wrong**:
  1. **Lumen Erythrocyte (`Blood`) Modality Gap**: Dissociated droplet scRNA-seq (`T1`) captures circulating lumen red blood cells (`Hba-a1`, `Hbb-bh1`, `Alas2` — jumping from `~1.2%` at E9.5 to `~15.3%` at E10.5), whereas cryosectioned 3D MERFISH (`T2`) washes lumen RBCs out (`~0%`). Unfiltered cross-modal `RNA -> MERFISH` transfer distorts pseudobulk fold-changes (`r ≈ 0.34` before RBC/compartment alignment).
  2. **Thoracic/Pharyngeal FOV Dilution**: When an intermediate stage captures a wider pharyngeal/thoracic slab (`Dorsal-PAM`, `Branch Arch`, `Hepatocytes`), raw cardiomyocyte fraction drops (`~30% -> ~15%`), flipping naive pseudobulk extrapolation signs on `Myh6/Tnnt2/Actc1`.
- **What `vec_trap_check.py` checks**: Audits canonical marker modules (`erythroid_lumen_rbc`, `core_cardiomyocyte`, `epicardial_vascular`, `extracardiac_pharyngeal_hepatic`) between reference and predicted `.h5ad` files.

### 3. The Task-3 `severity_slope` $R^2 \le 0.01$ Hard Cliff (`T3`)
- **What goes wrong**: `severity_slope` carries **25% of the entire Task 3 score**. In `veckit`, if OLS slope $\beta \le 0$, $\mathrm{std}(\Delta_{\text{pred}}) < 0.01\,\mathrm{std}(\Delta_{\text{true}})$, or **$R^2 \le 0.01$ on called DE genes**, the metric discontinuously drops to $\ln(10^{-3}) = -6.9078$ (**exact `50.0` floor**), even when genome-wide `de_direction` is $>57$.
- **What `vec_trap_check.py` checks**: On any local validation knockout (`Mab21l2` / unlocked `Gata4`), reports exact `n_de_genes`, `std_ratio`, `beta`, `r2_on_de_genes`, and cliff proximity.

### 4. P3 Cell-Count Bounds, Duplicate 3D Coordinates & `expm1` 10k-Simplex Drift (`All Boards`)
- Verifies exact P3 board cell limits (including `T2:heart:test_extrap`'s **`[500, 25179]`** bound—note `veckit` subsamples `1,500–2,000` cells internally so oversized uploads add zero score and get rejected), duplicate 3D coordinates (which corrupt 15-NN `neighborhood_mmd`), and `expm1(X).sum(axis=1) == 10,000` library scaling (since `p=0.5` `variogram_score` scales directly with expression magnitude).

---

## Quickstart

### Installation
```bash
git clone https://github.com/Chelsea-19/vec-p3-silent-traps.git
cd vec-p3-silent-traps
pip install -r requirements.txt
```

### Run the Zero-Data Synthetic Walkthrough & Unit Tests
```bash
python examples/run_synthetic_demo.py
pytest -q
```

### Audit Your Own Candidate `.h5ad` Before Using a P3 Slot
```bash
# Task 2 Heart Extrapolation pre-upload audit against E10.5 or E9.5 reference
python vec_trap_check.py path/to/T2_heart_pred.h5ad \
  --board T2:heart:test_extrap \
  --ref path/to/E10.5.h5ad \
  --panel path/to/T2__heart__test_extrap.genes.txt

# Task 2 Embryo Interpolation pre-upload audit
python vec_trap_check.py path/to/T2_embryo_pred.h5ad \
  --board T2:embryo:test_interp \
  --ref path/to/E7.5.h5ad

# Task 3 local validation check for the severity_slope R^2 <= 0.01 cliff
python vec_trap_check.py path/to/T3_val_pred.h5ad \
  --board T3:gata4 \
  --ref path/to/E8.75.h5ad \
  --val-true path/to/E8.75_gata4_ko_1.h5ad
```

---

## Data & Rules Compliance Note
- **Zero competition data**: All scripts and tests generate purely synthetic point clouds and count matrices on the fly.
- **Read-only & offline**: Makes zero network calls and never modifies input `.h5ad` files.

## License
MIT License.
