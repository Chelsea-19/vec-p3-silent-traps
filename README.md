# VEC Silent Score-Killers (`vec-p3-silent-traps`)

[![CI](https://github.com/Chelsea-19/vec-p3-silent-traps/actions/workflows/ci.yml/badge.svg)](https://github.com/Chelsea-19/vec-p3-silent-traps/actions/workflows/ci.yml)
[![Python 3.11+](https://img.shields.io/badge/python-3.11%2B-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](./LICENSE)

**[中文文档 (Chinese Guide) →](./README.zh-CN.md)**

A lightweight, read-only pre-submission diagnostic CLI and synthetic walkthrough for the **Virtual Embryo Challenge (NeurIPS 2026)**.

In Phase 3 (P3), each team only gets **2 official submissions per test subtask across the entire final phase**. Standard format checks verify matrix shape, gene names, and non-negativity—but they intentionally tell you nothing about **silent structural and biological traps** that pass format validation while costing **10–30+ leaderboard points** (or triggering cell-limit rejections).

`vec_trap_check.py` catches **four specific VEC score-killers** locally in seconds using streaming `h5py` (`<200 MB` RAM, zero competition data bundled):

![vec-p3-silent-traps Diagnostic Architecture](./docs/assets/architecture.svg)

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

### 1. Installation
```bash
git clone https://github.com/Chelsea-19/vec-p3-silent-traps.git
cd vec-p3-silent-traps
pip install -r requirements.txt
```

### 2. Run the Zero-Data Synthetic Walkthrough & Unit Tests
```bash
python -m pytest -v
python examples/run_synthetic_demo.py
```

#### Verified Test Output (`pytest -v`)
```text
============================= test session starts =============================
collected 4 items

tests/test_vec_trap_check.py::test_detects_z_slice_truncation_vs_uniform_sampling PASSED [ 25%]
tests/test_vec_trap_check.py::test_detects_p3_cell_count_overflow_25179 PASSED [ 50%]
tests/test_vec_trap_check.py::test_detects_rbc_and_fov_dilution PASSED   [ 75%]
tests/test_vec_trap_check.py::test_t3_severity_slope_cliff_vs_calibrated PASSED [100%]

============================== 4 passed ==============================
```

#### Verified Walkthrough Output (`python examples/run_synthetic_demo.py`)
```text
=== Case 1: Z-Sorted Prefix Slice Trap (`adata[:1500]` collapses occupancy_dice!) ===
{
  "status": "FAIL",
  "dice": 0.5702,
  "findings": [
    {
      "severity": "INFO",
      "code": "SPATIALLY_SORTED_ROWS",
      "msg": "Cells are strongly ordered in space along row index (max |lag-1 r|=1.000, per-axis=[0.2705, 0.0592, 1.0]). NEVER take prefix slices like adata[:k] or X_sorted[:8000] for PCA/OT \u2014 use uniform/shuffled indices!"
    },
    {
      "severity": "ERROR",
      "code": "LOW_OCCUPANCY_DICE_VS_REF",
      "msg": "Canonical 16^3 occupancy_dice vs reference is only 0.5702 (<0.58)! Likely caused by z-slice truncation (`[:k]`), barycentric coordinate averaging (shell collapse), or left/right-handed mirror reflection."
    }
  ]
}

=== Case 2: Fixed Uniform Random Subsample (`rng.choice` preserves 3D occupancy!) ===
{
  "status": "PASS",
  "dice": 0.9259,
  "findings": [
    {
      "severity": "INFO",
      "code": "SPATIALLY_SORTED_ROWS",
      "msg": "Cells are strongly ordered in space along row index (max |lag-1 r|=1.000, per-axis=[0.2303, 0.2401, 1.0]). NEVER take prefix slices like adata[:k] or X_sorted[:8000] for PCA/OT \u2014 use uniform/shuffled indices!"
    }
  ]
}

=== Case 3: Task-3 `severity_slope` R^2 <= 0.01 Discontinuous Cliff ===
{
  "status": "FAIL",
  "t3_diag": {
    "n_de_genes": 35,
    "std_ratio": 0.3939,
    "beta": 0.7877,
    "r2_on_de_genes": -1.9511,
    "cliff_triggered": true,
    "raw_severity_slope": -6.90776
  },
  "findings": [
    {
      "severity": "INFO",
      "code": "SPATIALLY_SORTED_ROWS",
      "msg": "Cells are strongly ordered in space along row index (max |lag-1 r|=1.000, per-axis=[0.2303, 0.2401, 1.0]). NEVER take prefix slices like adata[:k] or X_sorted[:8000] for PCA/OT \u2014 use uniform/shuffled indices!"
    },
    {
      "severity": "WARN",
      "code": "LUMEN_RBC_MODALITY_SHIFT",
      "msg": "Erythroid/hemoglobin marker mean shifted from 1.379 (ref) to 1.796 (pred). Note: dissociated scRNA captures lumen RBCs (up to ~15% at E10.5) whereas cryosectioned MERFISH washes them out (~0%)."
    },
    {
      "severity": "ERROR",
      "code": "T3_SLOPE_CLIFF_TRIGGERED",
      "msg": "Task-3 severity_slope hit the hard floor (-6.9078 => 50.0 skill) because R^2=-1.9511 (<=0.01)! Tip: model lineage-specific progenitor depletion + stage arrest on intact WT cells rather than tiny uniform shifts."
    }
  ]
}
```

### 3. Reproducible Synthetic CLI Check (`vec_trap_check.py`)
Generate a deterministic synthetic `.h5ad` reference plus both a Z-truncated (`bad_zslice.h5ad`) and uniformly subsampled (`good_uniform.h5ad`) candidate, then audit them directly with the CLI:

```bash
python -c "
from pathlib import Path
import numpy as np
from examples.run_synthetic_demo import make_simplex_10k, write_synthetic_h5ad

out = Path('demo_synth'); out.mkdir(exist_ok=True)
rng = np.random.default_rng(42)
genes = ['Myh6','Myh7','Tnnt2','Actc1','Nppa','Hba-a1','Hbb-bh1','Alas2','Afp','Alb','Tbx1','Crabp1'] + [f'Gene_{i:03d}' for i in range(488)]
n = 4000
theta = rng.uniform(0, 2 * np.pi, n)
z = np.sort(rng.uniform(-200.0, 200.0, n))
u = (z + 200.0) / 400.0
r = (25.0 + 115.0 * (u ** 0.75)) + rng.normal(0, 5.0, n)
C = np.column_stack([75.0 * np.sin(1.3 * np.pi * u) + r * np.cos(theta), 45.0 * np.cos(1.1 * np.pi * u) + 0.80 * r * np.sin(theta), z]).astype(np.float32)
raw = rng.gamma(0.8, 1.0, size=(n, 500)) * (rng.random((n, 500)) < 0.45)
raw[:, :5] += 8.0
X = make_simplex_10k(raw + 1e-3)
write_synthetic_h5ad(out / 'ref.h5ad', X, genes, C)
write_synthetic_h5ad(out / 'bad_zslice.h5ad', X[:1500], genes, C[:1500])
idx = np.sort(rng.choice(n, 1500, replace=False))
write_synthetic_h5ad(out / 'good_uniform.h5ad', X[idx], genes, C[idx])
"

# Prefix-sliced candidate -> FAIL (exit code 1)
python vec_trap_check.py demo_synth/bad_zslice.h5ad --board T2:heart:test_extrap --ref demo_synth/ref.h5ad

# Uniformly subsampled candidate -> PASS (exit code 0)
python vec_trap_check.py demo_synth/good_uniform.h5ad --board T2:heart:test_extrap --ref demo_synth/ref.h5ad
```

#### Verified CLI Terminal Output
`bad_zslice.h5ad` (exit code `1`):
```json
{
  "file": "demo_synth/bad_zslice.h5ad",
  "shape": [1500, 500],
  "board": "T2:heart:test_extrap",
  "summary_status": "FAIL",
  "error_count": 1,
  "warn_count": 0,
  "findings": [
    {
      "severity": "INFO",
      "code": "SPATIALLY_SORTED_ROWS",
      "msg": "Cells are strongly ordered in space along row index (max |lag-1 r|=1.000, per-axis=[0.2705, 0.0592, 1.0]). NEVER take prefix slices like adata[:k] or X_sorted[:8000] for PCA/OT — use uniform/shuffled indices!"
    },
    {
      "severity": "ERROR",
      "code": "LOW_OCCUPANCY_DICE_VS_REF",
      "msg": "Canonical 16^3 occupancy_dice vs reference is only 0.5702 (<0.58)! Likely caused by z-slice truncation (`[:k]`), barycentric coordinate averaging (shell collapse), or left/right-handed mirror reflection."
    }
  ],
  "geometry_3d": {
    "applicable": true,
    "rms_radius": 71.98,
    "canonical_aspect": [0.7728, 0.4834, 0.4113],
    "row_lag1_autocorr": [0.2705, 0.0592, 1.0],
    "occupied_16_cubed_voxels": 125,
    "occupancy_dice_vs_ref": 0.5702
  }
}
```

`good_uniform.h5ad` (exit code `0`):
```json
{
  "file": "demo_synth/good_uniform.h5ad",
  "shape": [1500, 500],
  "board": "T2:heart:test_extrap",
  "summary_status": "PASS",
  "error_count": 0,
  "warn_count": 0,
  "geometry_3d": {
    "applicable": true,
    "rms_radius": 151.455,
    "canonical_aspect": [0.8101, 0.4821, 0.3338],
    "row_lag1_autocorr": [0.2303, 0.2401, 1.0],
    "occupied_16_cubed_voxels": 106,
    "occupancy_dice_vs_ref": 0.9259
  }
}
```
*(Excerpted from the full JSON report; full output also includes `sha256`, `lineage_fov`, and `t3_slope_diagnostic`, and can be written to disk with `--json-out report.json`.)*

### 4. Audit Your Own Candidate `.h5ad` Before Using a P3 Slot
`vec_trap_check.py` exits with `0` on `PASS`/`WARN` and `1` on `FAIL` (`error_count > 0`), making it easy to gate pre-upload scripts.

```bash
# Task 2 Heart Extrapolation pre-upload audit against E10.5 or E9.5 reference
python vec_trap_check.py path/to/T2_heart_pred.h5ad \
  --board T2:heart:test_extrap \
  --ref path/to/E10.5.h5ad \
  --panel path/to/T2__heart__test_extrap.genes.txt \
  --json-out audit_t2_heart.json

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

Supported `--board` contracts: `T1:val`, `T1:test`, `T2:embryo:val_interp`, `T2:embryo:test_interp`, `T2:heart:val_interp`, `T2:heart:val_extrap`, `T2:heart:test_extrap`, `T3:gata4`, `T3:bcatenin`.

---

## Data & Rules Compliance Note
- **Zero competition data**: All scripts and tests generate purely synthetic point clouds and count matrices on the fly.
- **Read-only & offline**: Makes zero network calls and never modifies input `.h5ad` files.

## License
MIT License.
