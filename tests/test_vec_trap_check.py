"""Automated unit tests for vec_trap_check.py (100% synthetic HDF5 fixtures)."""
from __future__ import annotations

import sys
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from vec_trap_check import check_t3_slope_cliff, run_audit


def _write_h5ad(path: Path, X: np.ndarray, genes: list[str], coords: np.ndarray | None = None) -> None:
    with h5py.File(path, "w") as f:
        f.create_dataset("X", data=X.astype(np.float32))
        obs = f.create_group("obs")
        obs.attrs["_index"] = "_index"
        obs.create_dataset("_index", data=np.array([f"c_{i}".encode() for i in range(len(X))]))
        var = f.create_group("var")
        var.attrs["_index"] = "_index"
        var.create_dataset("_index", data=np.array([g.encode() for g in genes]))
        if coords is not None:
            obsm = f.create_group("obsm")
            obsm.create_dataset("spatial_3D", data=coords.astype(np.float32))


def _norm10k(A: np.ndarray) -> np.ndarray:
    A = np.maximum(A, 1e-4)
    return np.log1p(A * (10000.0 / A.sum(axis=1, keepdims=True))).astype(np.float32)


def test_detects_z_slice_truncation_vs_uniform_sampling(tmp_path: Path) -> None:
    rng = np.random.default_rng(0)
    genes = [f"G{i}" for i in range(500)]
    n = 3000
    th = rng.uniform(0, 2 * np.pi, n)
    z = np.sort(rng.uniform(-150.0, 150.0, n))
    u = (z + 150.0) / 300.0
    r = 20.0 + 100.0 * (u ** 0.8)
    C = np.column_stack([65 * np.sin(1.3 * np.pi * u) + r * np.cos(th), 40 * np.cos(np.pi * u) + 0.8 * r * np.sin(th), z]).astype(np.float32)
    X = _norm10k(rng.exponential(1.0, size=(n, 500)))

    ref_p = tmp_path / "ref.h5ad"
    bad_p = tmp_path / "zslice.h5ad"
    good_p = tmp_path / "uniform.h5ad"
    _write_h5ad(ref_p, X, genes, C)
    _write_h5ad(bad_p, X[:1000], genes, C[:1000])
    uni = np.sort(rng.choice(n, 1000, replace=False))
    _write_h5ad(good_p, X[uni], genes, C[uni])

    r_bad = run_audit(bad_p, board="T2:heart:test_extrap", ref_path=ref_p)
    r_good = run_audit(good_p, board="T2:heart:test_extrap", ref_path=ref_p)
    codes_bad = {f["code"] for f in r_bad["findings"]}
    assert "LOW_OCCUPANCY_DICE_VS_REF" in codes_bad
    assert r_good["geometry_3d"]["occupancy_dice_vs_ref"] > 0.70
    assert r_good["error_count"] == 0


def test_detects_p3_cell_count_overflow_25179(tmp_path: Path) -> None:
    rng = np.random.default_rng(1)
    genes = [f"G{i}" for i in range(500)]
    X = _norm10k(rng.uniform(0.1, 1.0, size=(26000, 500)))
    C = rng.normal(size=(26000, 3)).astype(np.float32)
    p = tmp_path / "overflow.h5ad"
    _write_h5ad(p, X, genes, C)

    rep = run_audit(p, board="T2:heart:test_extrap")
    codes = {f["code"] for f in rep["findings"]}
    assert "CELL_COUNT_OUT_OF_BOUNDS" in codes
    assert rep["summary_status"] == "FAIL"


def test_detects_rbc_and_fov_dilution(tmp_path: Path) -> None:
    rng = np.random.default_rng(2)
    genes = ["Myh6", "Myh7", "Tnnt2", "Hba-a1", "Hbb-bh1", "Afp", "Alb", "Tbx1"] + [f"G{i}" for i in range(492)]
    raw_ref = rng.uniform(0.1, 0.5, size=(600, 500))
    raw_ref[:, :3] = 12.0  # strong cardiac signal, low RBC & hepatic
    raw_pred = rng.uniform(0.1, 0.5, size=(600, 500))
    raw_pred[:, :3] = 1.5   # diluted cardiac
    raw_pred[:, 3:5] = 15.0 # lumen RBC spike
    raw_pred[:, 5:8] = 10.0 # hepatic/pharyngeal spike

    C = rng.normal(size=(600, 3)).astype(np.float32)
    ref_p, pred_p = tmp_path / "ref.h5ad", tmp_path / "pred.h5ad"
    _write_h5ad(ref_p, _norm10k(raw_ref), genes, C)
    _write_h5ad(pred_p, _norm10k(raw_pred), genes, C + rng.normal(0, 1e-3, size=C.shape).astype(np.float32))

    rep = run_audit(pred_p, board="T2:heart:test_extrap", ref_path=ref_p)
    codes = {f["code"] for f in rep["findings"]}
    assert "LUMEN_RBC_MODALITY_SHIFT" in codes
    assert "DISSECTION_FOV_DILUTION" in codes


def test_t3_severity_slope_cliff_vs_calibrated() -> None:
    rng = np.random.default_rng(3)
    ref = _norm10k(rng.uniform(0.2, 2.0, size=(800, 120)))
    true_raw = np.expm1(ref.copy())
    true_raw[:, :25] *= 3.5
    true_ko = _norm10k(true_raw)

    # Uncorrelated perturbation hits R^2 <= 0.01 cliff
    bad_pred = ref.copy()
    diag_bad = check_t3_slope_cliff(bad_pred, true_ko, ref)
    assert diag_bad["cliff_triggered"] is True
    assert diag_bad["raw_severity_slope"] < -6.9

    # Aligned perturbation clears cliff with high R^2
    good_raw = np.expm1(ref.copy())
    good_raw[:, :25] *= 3.0
    good_pred = _norm10k(good_raw)
    diag_good = check_t3_slope_cliff(good_pred, true_ko, ref)
    assert diag_good["cliff_triggered"] is False
    assert diag_good["r2_on_de_genes"] > 0.85
