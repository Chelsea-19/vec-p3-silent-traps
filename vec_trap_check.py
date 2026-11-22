#!/usr/bin/env python3
"""vec_trap_check.py — Pre-Submission Diagnostic CLI for Silent Score-Killers in the Virtual Embryo Challenge.

Detects four high-cost silent failure modes that pass basic schema checks yet severely degrade
leaderboard skill scores or trigger server-side P3 rejections:
  1. Cryosection Z-Ordering & Sorted-Subsample Truncation (collapses 3D `occupancy_dice` while `d2_shape` looks fine)
  2. Cross-Stage Dissection Field-of-View (FOV) & Lumen-RBC Modality Dilution (`T1` & `T2` sign-inversions)
  3. Task-3 `severity_slope` R^2 <= 0.01 & Signal-Floor Discontinuous Cliff (`T3` stuck at 50.0 floor)
  4. P3 Board Cell-Count Bounds, Duplicate 3D Coordinates & `expm1` Simplex Drift (`variogram` p=0.5 inflation)

Zero competition data is bundled. Works directly on any `.h5ad` via `h5py` + `numpy` + `scipy`
(low-memory streaming HDF5 reader; `anndata` is not required to inspect files).

License: MIT
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path
from typing import Any

import h5py
import numpy as np
from scipy import sparse
from scipy.stats import mannwhitneyu

BOARD_CONTRACTS: dict[str, dict[str, Any]] = {
    "T1:val": {"task": "T1", "n_genes": 32285, "min_cells": 1000, "max_cells": 5118, "needs_coords": False},
    "T1:test": {"task": "T1", "n_genes": 32285, "min_cells": 1000, "max_cells": 5118, "needs_coords": False},
    "T2:embryo:val_interp": {"task": "T2", "n_genes": 498, "min_cells": 583, "max_cells": 5000, "needs_coords": True},
    "T2:embryo:test_interp": {"task": "T2", "n_genes": 497, "min_cells": 500, "max_cells": 5000, "needs_coords": True},
    "T2:heart:val_interp": {"task": "T2", "n_genes": 500, "min_cells": 1000, "max_cells": 17616, "needs_coords": True},
    "T2:heart:val_extrap": {"task": "T2", "n_genes": 500, "min_cells": 1000, "max_cells": 25179, "needs_coords": True},
    "T2:heart:test_extrap": {"task": "T2", "n_genes": 500, "min_cells": 500, "max_cells": 25179, "needs_coords": True},
    "T3:gata4": {"task": "T3", "n_genes": 500, "min_cells": 1000, "max_cells": 7449, "needs_coords": True},
    "T3:bcatenin": {"task": "T3", "n_genes": 500, "min_cells": 500, "max_cells": 7449, "needs_coords": True},
}

LINEAGE_MARKERS: dict[str, list[str]] = {
    "erythroid_lumen_rbc": ["Hba-a1", "Hba-x", "Hbb-bh1", "Hbb-bs", "Hbb-y", "Alas2", "Gypa"],
    "core_cardiomyocyte": ["Myh6", "Myh7", "Tnnt2", "Actc1", "Myl2", "Myl7", "Nppa", "Ttn", "Nkx2-5"],
    "epicardial_vascular": ["Wt1", "Tbx18", "Aldh1a2", "Pecam1", "Cdh5", "Emcn", "Kdr"],
    "extracardiac_pharyngeal_hepatic": ["Afp", "Alb", "Ttr", "Foxa2", "Tbx1", "Crabp1", "Sox2", "Pax6"],
}

SEVERITY_LOG_WORST = float(np.log(1e-3))  # -6.907755...


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def read_h5ad_light(path: Path, max_dense_rows: int = 30000, seed: int = 0) -> dict[str, Any]:
    """Read `.h5ad` metadata, coordinates, pseudobulk, and a bounded random cell sample via h5py."""
    rng = np.random.default_rng(seed)
    with h5py.File(path, "r") as f:
        var_idx_key = f["var"].attrs.get("_index", "_index")
        if isinstance(var_idx_key, bytes):
            var_idx_key = var_idx_key.decode("utf-8")
        genes = [g.decode("utf-8") if isinstance(g, bytes) else str(g) for g in f["var"][var_idx_key][:]]

        obs_idx_key = f["obs"].attrs.get("_index", "_index")
        if isinstance(obs_idx_key, bytes):
            obs_idx_key = obs_idx_key.decode("utf-8")
        obs_ids = [o.decode("utf-8") if isinstance(o, bytes) else str(o) for o in f["obs"][obs_idx_key][:]]
        n_obs = len(obs_ids)
        n_vars = len(genes)

        x_node = f["X"]
        if isinstance(x_node, h5py.Dataset):
            shape = x_node.shape
            if n_obs <= max_dense_rows:
                X_sample = np.asarray(x_node[:], dtype=np.float32)
                pb = X_sample.astype(np.float64).mean(axis=0)
                x_min = float(np.nanmin(X_sample)) if X_sample.size else 0.0
                x_max = float(np.nanmax(X_sample)) if X_sample.size else 0.0
                has_nonfinite = bool(not np.isfinite(X_sample).all())
            else:
                sel = np.sort(rng.choice(n_obs, max_dense_rows, replace=False))
                X_sample = np.asarray(x_node[sel], dtype=np.float32)
                pb_acc = np.zeros(n_vars, dtype=np.float64)
                x_min, x_max, has_nonfinite = float("inf"), float("-inf"), False
                for s in range(0, n_obs, 8192):
                    chunk = np.asarray(x_node[s : min(n_obs, s + 8192)], dtype=np.float32)
                    has_nonfinite = has_nonfinite or (not np.isfinite(chunk).all())
                    x_min = min(x_min, float(np.nanmin(chunk)))
                    x_max = max(x_max, float(np.nanmax(chunk)))
                    pb_acc += chunk.astype(np.float64).sum(axis=0)
                pb = pb_acc / max(n_obs, 1)
        else:
            enc = x_node.attrs.get("encoding-type", b"csr_matrix")
            if isinstance(enc, bytes):
                enc = enc.decode("utf-8")
            shape = tuple(int(v) for v in x_node.attrs["shape"])
            data = x_node["data"][:]
            indices = x_node["indices"][:]
            indptr = x_node["indptr"][:]
            mat = (sparse.csr_matrix if "csr" in str(enc) else sparse.csc_matrix)((data, indices, indptr), shape=shape).tocsr()
            has_nonfinite = bool(not np.isfinite(data).all())
            x_min = float(min(0.0, float(np.nanmin(data)))) if data.size else 0.0
            x_max = float(max(0.0, float(np.nanmax(data)))) if data.size else 0.0
            pb = np.asarray(mat.mean(axis=0)).ravel().astype(np.float64)
            sel = np.arange(n_obs) if n_obs <= max_dense_rows else np.sort(rng.choice(n_obs, max_dense_rows, replace=False))
            X_sample = mat[sel].toarray().astype(np.float32)

        coords = None
        if "obsm" in f and "spatial_3D" in f["obsm"]:
            coords = np.asarray(f["obsm"]["spatial_3D"][:], dtype=np.float32)

    return {
        "path": str(path),
        "sha256": sha256_file(path),
        "n_obs": n_obs,
        "n_vars": n_vars,
        "shape": list(shape),
        "genes": genes,
        "obs_unique": len(set(obs_ids)) == n_obs,
        "var_unique": len(set(genes)) == n_vars,
        "has_nonfinite": has_nonfinite,
        "x_min": x_min,
        "x_max": x_max,
        "pb": pb,
        "X_sample": X_sample,
        "coords": coords,
    }


def check_contract_and_simplex(data: dict[str, Any], board: str | None = None, panel_file: Path | None = None) -> list[dict[str, Any]]:
    """Trap 4: Check P3 cell-count bounds, gene ordering, duplicate coordinates, and expm1(X) simplex drift."""
    findings: list[dict[str, Any]] = []
    n_obs, n_vars = data["n_obs"], data["n_vars"]

    if data["has_nonfinite"]:
        findings.append({"severity": "ERROR", "code": "NONFINITE_X", "msg": ".X contains NaN or Inf; server rejects file."})
    if data["x_min"] < 0.0:
        findings.append({"severity": "ERROR", "code": "NEGATIVE_X", "msg": f".X has negative min={data['x_min']:.5f}; centred/z-scored matrices are rejected."})
    if not data["obs_unique"]:
        findings.append({"severity": "WARN", "code": "DUPLICATE_OBS_NAMES", "msg": "obs_names contain duplicates."})

    lin_sums = np.expm1(np.clip(data["X_sample"].astype(np.float64), 0.0, 25.0)).sum(axis=1)
    q10, q50, q90 = [float(q) for q in np.quantile(lin_sums, [0.1, 0.5, 0.9])]
    empty_rows = int((lin_sums <= 1e-8).sum())
    if empty_rows > 0:
        findings.append({"severity": "WARN", "code": "EMPTY_CELL_ROWS", "msg": f"{empty_rows} sampled cells are all-zero."})
    if n_vars >= 400 and (abs(q50 - 10000.0) > 1500.0):
        findings.append({
            "severity": "WARN",
            "code": "SIMPLEX_SCALE_DRIFT",
            "msg": (
                f"Median linear sum expm1(X).sum(1) is {q50:.1f} (q10={q10:.1f}, q90={q90:.1f}) vs standard 10,000. "
                "Remember CSS/variogram (p=0.5) scales with expression magnitude (4x scale => 4x error)!"
            ),
        })

    if board and board in BOARD_CONTRACTS:
        spec = BOARD_CONTRACTS[board]
        if n_vars != spec["n_genes"]:
            findings.append({
                "severity": "ERROR",
                "code": "GENE_COUNT_MISMATCH",
                "msg": f"Board {board} expects {spec['n_genes']} genes, got {n_vars}.",
            })
        if not (spec["min_cells"] <= n_obs <= spec["max_cells"]):
            findings.append({
                "severity": "ERROR",
                "code": "CELL_COUNT_OUT_OF_BOUNDS",
                "msg": (
                    f"Board {board} accepts [{spec['min_cells']}, {spec['max_cells']}] cells, got {n_obs}. "
                    "(Server rejects out-of-range cell counts; subsample randomly before upload.)"
                ),
            })
        if spec["needs_coords"] and data["coords"] is None:
            findings.append({"severity": "ERROR", "code": "MISSING_SPATIAL_3D", "msg": f"Board {board} requires obsm['spatial_3D']."})
        if (not spec["needs_coords"]) and data["coords"] is not None:
            findings.append({"severity": "WARN", "code": "UNNEEDED_SPATIAL_3D", "msg": "Task 1 ignores/expects no spatial_3D."})

    if panel_file is not None and panel_file.exists():
        expected = [x.strip() for x in panel_file.read_text(encoding="utf-8").splitlines() if x.strip()]
        if data["genes"] != expected:
            same_set = set(data["genes"]) == set(expected)
            findings.append({
                "severity": "ERROR",
                "code": "GENE_ORDER_MISMATCH",
                "msg": "Exact gene order does not match panel file" + (" (same set, wrong order — reindex before upload!)." if same_set else "."),
            })

    if data["coords"] is not None:
        C = data["coords"]
        if C.ndim != 2 or C.shape[0] != n_obs or C.shape[1] < 3:
            findings.append({"severity": "ERROR", "code": "BAD_COORD_SHAPE", "msg": f"spatial_3D shape {C.shape} invalid for {n_obs} cells."})
        elif not np.isfinite(C[:, :3]).all():
            findings.append({"severity": "ERROR", "code": "NONFINITE_COORDS", "msg": "spatial_3D contains NaN or Inf."})
        else:
            C3 = C[:, :3]
            n_uniq = len(np.unique(np.round(C3, 5), axis=0))
            if n_uniq < n_obs:
                findings.append({
                    "severity": "WARN",
                    "code": "DUPLICATE_3D_COORDS",
                    "msg": f"{n_obs - n_uniq} cells share identical 3D coordinates (degrades 15-NN neighborhood_mmd!).",
                })
    return findings


def check_z_slice_and_3d_geometry(data: dict[str, Any], ref_data: dict[str, Any] | None = None) -> dict[str, Any]:
    """Trap 1: Detect cryosection Z-ordering in row order and slab-truncation vs reference point cloud."""
    C = data.get("coords")
    if C is None or C.ndim != 2 or C.shape[1] < 3 or len(C) < 20:
        return {"applicable": False, "findings": []}

    C3 = C[:, :3].astype(np.float64)
    Xc = C3 - C3.mean(axis=0, keepdims=True)
    rms = float(np.sqrt((Xc ** 2).sum(axis=1).mean()))
    findings: list[dict[str, Any]] = []
    if rms < 1e-9:
        findings.append({"severity": "ERROR", "code": "COLLAPSED_POINT_CLOUD", "msg": "All 3D coordinates collapse to a single point."})
        return {"applicable": True, "rms_radius": 0.0, "findings": findings}

    _, svals, Vt = np.linalg.svd(Xc / rms, full_matrices=False)
    if np.linalg.det(Vt) < 0:
        Vt[-1] *= -1
    aspect = (svals / np.linalg.norm(svals)).tolist()
    Z = (Xc @ Vt.T) / rms

    lag1_corrs = []
    for k in range(3):
        col = C3[:, k]
        r1 = float(np.corrcoef(col[:-1], col[1:])[0, 1]) if np.std(col) > 1e-9 else 1.0
        lag1_corrs.append(round(r1, 4))
    max_lag1 = max(abs(r) for r in lag1_corrs)

    if max_lag1 > 0.85:
        findings.append({
            "severity": "INFO",
            "code": "SPATIALLY_SORTED_ROWS",
            "msg": (
                f"Cells are strongly ordered in space along row index (max |lag-1 r|={max_lag1:.3f}, per-axis={lag1_corrs}). "
                "NEVER take prefix slices like adata[:k] or X_sorted[:8000] for PCA/OT — use uniform/shuffled indices!"
            ),
        })

    if min(aspect) < 0.12:
        findings.append({
            "severity": "ERROR",
            "code": "PLANAR_2D_COLLAPSE",
            "msg": f"Smallest canonical 3D singular aspect ratio is {min(aspect):.4f} (<0.12): 2D slice or collapsed axis!",
        })
    elif abs(aspect[1] - aspect[2]) / max(aspect[1], 1e-8) < 0.08:
        findings.append({
            "severity": "INFO",
            "code": "TIED_PCA_AXES",
            "msg": (
                f"Principal axes 2 & 3 are nearly tied (aspect={[round(a, 4) for a in aspect]}). "
                "4-sign-flip PCA canonicalization can permute axes across stages; use 24-proper-rotation SO(3) registration."
            ),
        })

    def vox_set(Z_arr: np.ndarray) -> set[tuple[int, int, int]]:
        v = np.floor((np.clip(Z_arr, -3.0, 3.0 - 1e-9) + 3.0) / 6.0 * 16).astype(int)
        return set(map(tuple, v))

    occ_pred = vox_set(Z)
    dice_vs_ref = None
    if ref_data is not None and ref_data.get("coords") is not None:
        Cr = ref_data["coords"][:, :3].astype(np.float64)
        Xcr = Cr - Cr.mean(axis=0, keepdims=True)
        rmsr = float(np.sqrt((Xcr ** 2).sum(axis=1).mean()))
        if rmsr > 1e-9:
            _, _, Vtr = np.linalg.svd(Xcr / rmsr, full_matrices=False)
            if np.linalg.det(Vtr) < 0:
                Vtr[-1] *= -1
            Zr = (Xcr @ Vtr.T) / rmsr
            n_common = min(len(Z), len(Zr), 5000)
            Zp_m = Z[np.random.default_rng(0).choice(len(Z), n_common, replace=False)]
            Zr_m = Zr[np.random.default_rng(0).choice(len(Zr), n_common, replace=False)]
            ob = vox_set(Zr_m)
            best_d = 0.0
            for fl in [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]:
                oa = vox_set(Zp_m * np.asarray(fl, dtype=float))
                best_d = max(best_d, 2.0 * len(oa & ob) / max(len(oa) + len(ob), 1))
            dice_vs_ref = round(best_d, 4)
            if best_d < 0.58:
                findings.append({
                    "severity": "ERROR",
                    "code": "LOW_OCCUPANCY_DICE_VS_REF",
                    "msg": (
                        f"Canonical 16^3 occupancy_dice vs reference is only {best_d:.4f} (<0.58)! "
                        "Likely caused by z-slice truncation (`[:k]`), barycentric coordinate averaging (shell collapse), "
                        "or left/right-handed mirror reflection."
                    ),
                })
            elif best_d < 0.76:
                findings.append({
                    "severity": "WARN",
                    "code": "DEGRADED_OCCUPANCY_DICE_VS_REF",
                    "msg": (
                        f"Canonical 16^3 occupancy_dice vs reference is {best_d:.4f} (<0.76; VEC floor anchors sit near 0.70-0.77). "
                        "Check for partial z-slice truncation or non-uniform spatial depletion."
                    ),
                })

    return {
        "applicable": True,
        "rms_radius": round(rms, 3),
        "canonical_aspect": [round(a, 4) for a in aspect],
        "row_lag1_autocorr": lag1_corrs,
        "occupied_16_cubed_voxels": len(occ_pred),
        "occupancy_dice_vs_ref": dice_vs_ref,
        "findings": findings,
    }


def check_fov_and_rbc_dilution(pred_data: dict[str, Any], ref_data: dict[str, Any] | None = None) -> dict[str, Any]:
    """Trap 2: Audit canonical lineage & lumen-RBC marker modules for FOV/modality dilution shifts."""
    genes = pred_data["genes"]
    g2i = {g.lower(): i for i, g in enumerate(genes)}
    mod_scores_pred: dict[str, float] = {}
    mod_hits: dict[str, list[str]] = {}
    for mod, mlist in LINEAGE_MARKERS.items():
        idxs = [g2i[m.lower()] for m in mlist if m.lower() in g2i]
        mod_hits[mod] = [genes[i] for i in idxs]
        mod_scores_pred[mod] = round(float(pred_data["pb"][idxs].mean()), 4) if idxs else 0.0

    findings: list[dict[str, Any]] = []
    mod_scores_ref: dict[str, float] | None = None
    if ref_data is not None and ref_data["genes"] == genes:
        mod_scores_ref = {}
        for mod, mlist in LINEAGE_MARKERS.items():
            idxs = [g2i[m.lower()] for m in mlist if m.lower() in g2i]
            mod_scores_ref[mod] = round(float(ref_data["pb"][idxs].mean()), 4) if idxs else 0.0

        rbc_p, rbc_r = mod_scores_pred["erythroid_lumen_rbc"], mod_scores_ref["erythroid_lumen_rbc"]
        if abs(rbc_p - rbc_r) > 0.35:
            findings.append({
                "severity": "WARN",
                "code": "LUMEN_RBC_MODALITY_SHIFT",
                "msg": (
                    f"Erythroid/hemoglobin marker mean shifted from {rbc_r:.3f} (ref) to {rbc_p:.3f} (pred). "
                    "Note: dissociated scRNA captures lumen RBCs (up to ~15% at E10.5) whereas cryosectioned MERFISH washes them out (~0%)."
                ),
            })
        cm_p_lin = math.expm1(mod_scores_pred["core_cardiomyocyte"])
        cm_r_lin = math.expm1(mod_scores_ref["core_cardiomyocyte"])
        ec_p_lin = math.expm1(mod_scores_pred["extracardiac_pharyngeal_hepatic"])
        ec_r_lin = math.expm1(mod_scores_ref["extracardiac_pharyngeal_hepatic"])
        if cm_r_lin > 0.5 and (cm_p_lin < 0.65 * cm_r_lin) and (ec_p_lin > 1.30 * max(ec_r_lin, 0.05)):
            findings.append({
                "severity": "WARN",
                "code": "DISSECTION_FOV_DILUTION",
                "msg": (
                    f"Core cardiomyocyte markers dropped ({mod_scores_ref['core_cardiomyocyte']:.3f} -> {mod_scores_pred['core_cardiomyocyte']:.3f} log1p) "
                    f"while pharyngeal/hepatic markers rose ({mod_scores_ref['extracardiac_pharyngeal_hepatic']:.3f} -> "
                    f"{mod_scores_pred['extracardiac_pharyngeal_hepatic']:.3f}). Check whether wider thoracic/pharyngeal FOV diluted organ proportions."
                ),
            })

    return {
        "matched_markers": mod_hits,
        "pred_module_means": mod_scores_pred,
        "ref_module_means": mod_scores_ref,
        "findings": findings,
    }


def check_t3_slope_cliff(pred_X: np.ndarray, true_X: np.ndarray, ref_X: np.ndarray, alpha: float = 0.05, min_lfc: float = 0.25) -> dict[str, Any]:
    """Trap 3: Local validation diagnostic for the Task-3 `severity_slope` R^2 <= 0.01 hard cliff."""
    pb_ref = ref_X.astype(np.float64).mean(axis=0)
    dt_all = true_X.astype(np.float64).mean(axis=0) - pb_ref
    dp_all = pred_X.astype(np.float64).mean(axis=0) - pb_ref

    with np.errstate(all="ignore"):
        _, pvals = mannwhitneyu(true_X, ref_X, axis=0, alternative="two-sided")
    pvals = np.nan_to_num(pvals, nan=1.0)
    order = np.argsort(pvals)
    m = len(pvals)
    below = pvals[order] <= alpha * (np.arange(1, m + 1) / m)
    k = int(np.max(np.where(below)[0]) + 1) if below.any() else 0
    sig = order[:k]
    sig = sig[np.abs(dt_all[sig]) >= min_lfc]

    findings: list[dict[str, Any]] = []
    if len(sig) < 5:
        return {"n_de_genes": int(len(sig)), "cliff_triggered": False, "raw_severity_slope": None, "findings": findings}

    std_ratio = float(np.std(dp_all) / max(float(np.std(dt_all)), 1e-12))
    dp, dt = dp_all[sig], dt_all[sig]
    beta = float(dt @ dp) / max(float(dt @ dt), 1e-12)
    resid = dp - beta * dt
    r2 = 1.0 - float(resid @ resid) / max(float(((dp - dp.mean()) ** 2).sum()), 1e-12)

    cliff = (std_ratio < 0.01) or (beta <= 0.0) or (r2 <= 0.01)
    raw_val = SEVERITY_LOG_WORST if cliff else float(math.log(beta))

    if cliff:
        reason = (
            f"std_ratio={std_ratio:.4f} (<0.01)" if std_ratio < 0.01
            else (f"beta={beta:.4f} (<=0)" if beta <= 0.0 else f"R^2={r2:.4f} (<=0.01)")
        )
        findings.append({
            "severity": "ERROR",
            "code": "T3_SLOPE_CLIFF_TRIGGERED",
            "msg": (
                f"Task-3 severity_slope hit the hard floor (-6.9078 => 50.0 skill) because {reason}! "
                "Tip: model lineage-specific progenitor depletion + stage arrest on intact WT cells rather than tiny uniform shifts."
            ),
        })
    elif r2 < 0.05 or abs(math.log(beta)) > 1.2:
        findings.append({
            "severity": "WARN",
            "code": "T3_SLOPE_NEAR_CLIFF_OR_MISCALIBRATED",
            "msg": f"beta={beta:.3f} (log={math.log(beta):.3f}), R^2={r2:.4f}: close to R^2=0.01 cliff or magnitude miscalibrated (ideal beta=1.0).",
        })

    return {
        "n_de_genes": int(len(sig)),
        "std_ratio": round(std_ratio, 4),
        "beta": round(beta, 4),
        "r2_on_de_genes": round(r2, 4),
        "cliff_triggered": cliff,
        "raw_severity_slope": round(raw_val, 5),
        "findings": findings,
    }


def run_audit(
    pred_path: Path,
    board: str | None = None,
    ref_path: Path | None = None,
    val_true_path: Path | None = None,
    panel_file: Path | None = None,
) -> dict[str, Any]:
    pred = read_h5ad_light(pred_path)
    ref = read_h5ad_light(ref_path) if ref_path is not None else None
    contract_findings = check_contract_and_simplex(pred, board=board, panel_file=panel_file)
    geom_report = check_z_slice_and_3d_geometry(pred, ref_data=ref)
    fov_report = check_fov_and_rbc_dilution(pred, ref_data=ref)

    t3_report = None
    if val_true_path is not None and ref is not None:
        vt = read_h5ad_light(val_true_path)
        if pred["n_vars"] == vt["n_vars"] == ref["n_vars"]:
            t3_report = check_t3_slope_cliff(pred["X_sample"], vt["X_sample"], ref["X_sample"])

    all_findings = (
        contract_findings
        + geom_report.get("findings", [])
        + fov_report.get("findings", [])
        + (t3_report.get("findings", []) if t3_report else [])
    )
    n_err = sum(1 for f in all_findings if f["severity"] == "ERROR")
    n_warn = sum(1 for f in all_findings if f["severity"] == "WARN")

    return {
        "file": pred["path"],
        "sha256": pred["sha256"],
        "shape": pred["shape"],
        "board": board,
        "summary_status": "FAIL" if n_err > 0 else ("WARN" if n_warn > 0 else "PASS"),
        "error_count": n_err,
        "warn_count": n_warn,
        "findings": all_findings,
        "geometry_3d": {k: v for k, v in geom_report.items() if k != "findings"},
        "lineage_fov": {k: v for k, v in fov_report.items() if k != "findings"},
        "t3_slope_diagnostic": ({k: v for k, v in t3_report.items() if k != "findings"} if t3_report else None),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Pre-submission silent-trap auditor for Virtual Embryo Challenge .h5ad files.")
    parser.add_argument("pred_h5ad", type=Path, help="Candidate prediction .h5ad file (read-only).")
    parser.add_argument("--board", choices=sorted(BOARD_CONTRACTS.keys()), default=None, help="Target competition board key.")
    parser.add_argument("--ref", type=Path, default=None, help="Optional reference stage / wild-type .h5ad for 3D Dice & FOV comparison.")
    parser.add_argument("--val-true", type=Path, default=None, help="Optional local validation target .h5ad for Task-3 slope cliff check.")
    parser.add_argument("--panel", type=Path, default=None, help="Optional newline-separated expected gene list.")
    parser.add_argument("--json-out", type=Path, default=None, help="Optional path to save JSON report.")
    args = parser.parse_args(argv)

    report = run_audit(args.pred_h5ad, board=args.board, ref_path=args.ref, val_true_path=args.val_true, panel_file=args.panel)
    print(json.dumps(report, indent=2, ensure_ascii=False))
    if args.json_out is not None:
        args.json_out.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
    return 1 if report["error_count"] > 0 else 0


if __name__ == "__main__":
    sys.exit(main())
