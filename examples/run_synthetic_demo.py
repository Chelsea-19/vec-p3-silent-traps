#!/usr/bin/env python3
"""Runnable synthetic walkthrough demonstrating all four silent VEC failure modes (zero real data)."""
from __future__ import annotations

import json
import sys
import tempfile
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from vec_trap_check import run_audit


def write_synthetic_h5ad(path: Path, X: np.ndarray, genes: list[str], coords: np.ndarray | None = None) -> None:
    with h5py.File(path, "w") as f:
        f.create_dataset("X", data=X.astype(np.float32))
        obs = f.create_group("obs")
        obs.attrs["_index"] = "_index"
        obs.create_dataset("_index", data=np.array([f"cell_{i:05d}".encode() for i in range(len(X))]))
        var = f.create_group("var")
        var.attrs["_index"] = "_index"
        var.create_dataset("_index", data=np.array([g.encode() for g in genes]))
        if coords is not None:
            obsm = f.create_group("obsm")
            obsm.create_dataset("spatial_3D", data=coords.astype(np.float32))


def make_simplex_10k(raw_pos: np.ndarray) -> np.ndarray:
    s = raw_pos.sum(axis=1, keepdims=True)
    return np.log1p(raw_pos * (10000.0 / np.maximum(s, 1e-8))).astype(np.float32)


def main() -> None:
    rng = np.random.default_rng(42)
    genes = [
        "Myh6", "Myh7", "Tnnt2", "Actc1", "Nppa",
        "Hba-a1", "Hbb-bh1", "Alas2",
        "Afp", "Alb", "Tbx1", "Crabp1",
    ] + [f"Gene_{i:03d}" for i in range(488)]

    with tempfile.TemporaryDirectory() as tmp:
        tdir = Path(tmp)

        # Synthetic asymmetric looped embryonic heart/cup sorted along z (mimicking cryosection row order!)
        n_full = 4000
        theta = rng.uniform(0, 2 * np.pi, n_full)
        z = np.sort(rng.uniform(-200.0, 200.0, n_full))  # z-sorted sections!
        u = (z + 200.0) / 400.0  # 0 (ventral tip) -> 1 (looped cranial outflow/atria)
        r = (25.0 + 115.0 * (u ** 0.75)) + rng.normal(0, 5.0, n_full)
        cx = 75.0 * np.sin(1.3 * np.pi * u)
        cy = 45.0 * np.cos(1.1 * np.pi * u)
        C_ref = np.column_stack([cx + r * np.cos(theta), cy + 0.80 * r * np.sin(theta), z]).astype(np.float32)

        raw_ref = rng.gamma(0.8, 1.0, size=(n_full, 500)) * (rng.random((n_full, 500)) < 0.45)
        raw_ref[:, :5] += 8.0  # core cardiomyocyte markers
        X_ref = make_simplex_10k(raw_ref + 1e-3)
        ref_p = tdir / "ref_stage.h5ad"
        write_synthetic_h5ad(ref_p, X_ref, genes, C_ref)

        print("=== Case 1: Z-Sorted Prefix Slice Trap (`adata[:1500]` collapses occupancy_dice!) ===")
        zslice_p = tdir / "bad_zslice_pred.h5ad"
        write_synthetic_h5ad(zslice_p, X_ref[:1500], genes, C_ref[:1500])
        r1 = run_audit(zslice_p, board="T2:heart:test_extrap", ref_path=ref_p)
        print(json.dumps({"status": r1["summary_status"], "dice": r1["geometry_3d"]["occupancy_dice_vs_ref"], "findings": r1["findings"]}, indent=2))

        print("\n=== Case 2: Fixed Uniform Random Subsample (`rng.choice` preserves 3D occupancy!) ===")
        idx_uni = np.sort(rng.choice(n_full, 1500, replace=False))
        good_p = tdir / "good_uniform_pred.h5ad"
        write_synthetic_h5ad(good_p, X_ref[idx_uni], genes, C_ref[idx_uni])
        r2 = run_audit(good_p, board="T2:heart:test_extrap", ref_path=ref_p)
        print(json.dumps({"status": r2["summary_status"], "dice": r2["geometry_3d"]["occupancy_dice_vs_ref"], "findings": r2["findings"]}, indent=2))

        print("\n=== Case 3: Task-3 `severity_slope` R^2 <= 0.01 Discontinuous Cliff ===")
        raw_ko_true = raw_ref[:1500].copy()
        raw_ko_true[:, 20:55] *= 4.5  # real knockout response on 35 DE genes
        X_ko_true = make_simplex_10k(raw_ko_true + 1e-3)
        ko_true_p = tdir / "val_ko_true.h5ad"
        write_synthetic_h5ad(ko_true_p, X_ko_true, genes, C_ref[idx_uni])

        # Noisy tiny shift triggers R^2 <= 0.01 cliff (-6.9078 => 50.0 floor)
        raw_ko_bad = raw_ref[idx_uni] + rng.normal(0, 0.15, size=(1500, 500)).clip(0)
        X_ko_bad = make_simplex_10k(raw_ko_bad + 1e-3)
        ko_bad_p = tdir / "bad_t3_pred.h5ad"
        write_synthetic_h5ad(ko_bad_p, X_ko_bad, genes, C_ref[idx_uni])
        r3 = run_audit(ko_bad_p, board="T3:bcatenin", ref_path=ref_p, val_true_path=ko_true_p)
        print(json.dumps({"status": r3["summary_status"], "t3_diag": r3["t3_slope_diagnostic"], "findings": r3["findings"]}, indent=2))


if __name__ == "__main__":
    main()
