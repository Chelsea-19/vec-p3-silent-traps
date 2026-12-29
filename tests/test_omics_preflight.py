from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from omics_preflight import (SCHEMA, audit, build_manifest, freeze, file_sha256,
                             validate_contract, verify_manifest)

X = np.array([[0, 2, 1], [4, 0, 0], [1, 0, 2], [0, 3, 7]], dtype=np.float32)
C = np.array([[0, 0], [1, 0], [0, 1], [1, 1]], dtype=float)


def write(path, x=X, coords=C, *, encoding="dense", obs=None, genes=None):
    with h5py.File(path, "w") as f:
        f.attrs["encoding-type"] = "anndata"
        f.attrs["encoding-version"] = "0.1.0"
        for name, values in (("obs", obs or [f"c{i}" for i in range(x.shape[0])]),
                             ("var", genes or [f"g{i}" for i in range(x.shape[1])])):
            g = f.create_group(name)
            g.attrs["_index"] = "_index"
            g.attrs["encoding-type"] = "dataframe"
            g.attrs["encoding-version"] = "0.2.0"
            g.attrs["column-order"] = np.array([], dtype=h5py.string_dtype("utf-8"))
            ds = g.create_dataset("_index", data=np.array(values, dtype=h5py.string_dtype("utf-8")))
            ds.attrs["encoding-type"] = "string-array"
            ds.attrs["encoding-version"] = "0.2.0"
        if encoding == "dense":
            ds = f.create_dataset("X", data=x)
            ds.attrs["encoding-type"] = "array"
            ds.attrs["encoding-version"] = "0.2.0"
        else:
            mat = (sparse.csr_matrix if encoding == "csr" else sparse.csc_matrix)(x)
            g = f.create_group("X")
            g.attrs["encoding-type"] = encoding + "_matrix"
            g.attrs["encoding-version"] = "0.1.0"
            g.attrs["shape"] = x.shape
            for k in ("data", "indices", "indptr"):
                g.create_dataset(k, data=getattr(mat, k))
        if coords is not None:
            g = f.create_group("obsm")
            g.attrs["encoding-type"] = "dict"
            g.attrs["encoding-version"] = "0.1.0"
            ds = g.create_dataset("spatial", data=coords)
            ds.attrs["encoding-type"] = "array"
            ds.attrs["encoding-version"] = "0.2.0"


def codes(report):
    return {x["code"] for x in report["findings"]}


@pytest.mark.parametrize("encoding", ["dense", "csr", "csc"])
def test_storage_equivalence_and_readonly(tmp_path, encoding):
    p = tmp_path / "ref.h5ad"
    write(p, encoding=encoding)
    before = file_sha256(p)
    c = freeze(p, domain="counts", nonempty=True, bind_obs=True,
               spatial_key="spatial", dimensions=2, unique=True, bind_coords=True)
    assert audit(p, c)["status"] == "PASS"
    assert file_sha256(p) == before
    other = tmp_path / "recoded.h5ad"
    write(other, encoding="csc" if encoding != "csc" else "dense")
    assert audit(other, c)["status"] == "PASS"


@pytest.mark.parametrize("encoding", ["dense", "csr", "csc"])
def test_fractional_and_zero_row_are_opt_in(tmp_path, encoding):
    p = tmp_path / "x.h5ad"
    x = X.copy()
    x[0, 1] = 1.25
    x[1] = 0
    write(p, x, encoding=encoding)
    assert audit(p)["status"] == "PASS"
    c = {"schema": SCHEMA, "value_domain": "counts", "nonempty_rows": True}
    assert {"EMPTY_ROWS", "NONINTEGER_COUNTS"} <= codes(audit(p, c))
    assert audit(p, c, basic=True)["status"] == "PASS"


def test_signed_values_valid_unless_domain_declared(tmp_path):
    p = tmp_path / "x.h5ad"
    write(p, X - 1)
    assert audit(p)["status"] == "PASS"
    assert "NEGATIVE_X" in codes(audit(p, {"schema": SCHEMA, "value_domain": "nonnegative"}))


@pytest.mark.parametrize("encoding", ["csr", "csc", "dense"])
def test_nonfinite_values_detected(tmp_path, encoding):
    p = tmp_path / "x.h5ad"
    x = X.copy()
    x[0, 1] = np.nan
    write(p, x, encoding=encoding)
    assert "NONFINITE_X" in codes(audit(p))


@pytest.mark.parametrize("encoding", ["csr", "csc"])
def test_sparse_corruption_detected(tmp_path, encoding):
    p = tmp_path / "x.h5ad"
    write(p, encoding=encoding)
    with h5py.File(p, "r+") as f:
        f["X/indptr"][1] = f["X/indptr"][2] + 1
        f["X/indices"][0] = 99
    r = audit(p, {"schema": SCHEMA, "nonempty_rows": True})
    assert {"SPARSE_INDPTR", "SPARSE_INDEX_BOUNDS"} <= codes(r)
    assert "rows_without_finite_nonzero" not in r["metrics"]


@pytest.mark.parametrize("encoding", ["csr", "csc"])
def test_explicit_stored_zero_does_not_count_as_nonempty(tmp_path, encoding):
    p = tmp_path / "x.h5ad"
    write(p, encoding=encoding)
    with h5py.File(p, "r+") as f:
        f["X/data"][:] = 0
    assert "EMPTY_ROWS" in codes(audit(p, {"schema": SCHEMA, "nonempty_rows": True}))


def test_frozen_feature_and_observation_order(tmp_path):
    ref, bad = tmp_path / "ref.h5ad", tmp_path / "bad.h5ad"
    write(ref)
    c = freeze(ref, bind_obs=True)
    write(bad, X[::-1, ::-1], C[::-1], obs=["c3", "c2", "c1", "c0"],
          genes=["g2", "g1", "g0"])
    assert {"FEATURE_ORDER_MISMATCH", "OBS_ORDER_MISMATCH"} <= codes(audit(bad, c))
    assert audit(bad)["status"] == "PASS"


def test_coordinate_binding_and_unique_opt_in(tmp_path):
    ref, bad = tmp_path / "ref.h5ad", tmp_path / "bad.h5ad"
    write(ref)
    c = freeze(ref, spatial_key="spatial", unique=True, bind_coords=True, bind_obs=True)
    write(bad, coords=C[[1, 0, 2, 3]])
    assert "SPATIAL_BINDING_MISMATCH" in codes(audit(bad, c))
    assert audit(bad, c, basic=True)["status"] == "PASS"
    duplicate = C.copy()
    duplicate[0] = duplicate[1]
    write(bad, coords=duplicate)
    assert "DUPLICATE_COORDINATES" in codes(audit(bad, c))
    plain = {"schema": SCHEMA, "spatial": {"key": "spatial", "dimensions": 2}}
    assert audit(bad, plain)["status"] == "PASS"


def test_missing_spatial_and_axis_validation(tmp_path):
    p = tmp_path / "x.h5ad"
    write(p, coords=None, obs=["a", "a", "b", "c"], genes=["x", "", "z"])
    r = audit(p, {"schema": SCHEMA, "spatial": {"key": "spatial", "dimensions": 2}})
    assert {"OBS_DUPLICATE_ID", "FEATURE_EMPTY_ID", "UNREADABLE_OR_UNSUPPORTED"} <= codes(r)


def test_raw_matrix_has_independent_feature_axis(tmp_path):
    p = tmp_path / "x.h5ad"
    write(p, X[:, :2])
    with h5py.File(p, "r+") as f:
        raw = f.create_group("raw")
        raw.create_dataset("X", data=X)
        var = raw.create_group("var")
        var.attrs["_index"] = "_index"
        var.create_dataset("_index", data=np.array(["r0", "r1", "r2"], dtype="S"))
        layer = f.create_group("layers")
        layer.create_dataset("counts", data=X[:, :2])
    c = freeze(p, matrix="raw/X", domain="counts")
    assert c["shape"] == [4, 3] and audit(p, c)["status"] == "PASS"
    assert freeze(p, matrix="layers/counts")["shape"] == [4, 2]


def test_external_links_never_followed(tmp_path):
    p = tmp_path / "x.h5ad"
    write(p)
    other = tmp_path / "target.h5ad"
    write(other)
    with h5py.File(p, "r+") as f:
        del f["X"]
        f["X"] = h5py.ExternalLink(str(other), "/X")
    assert audit(p)["status"] == "FAIL"


@pytest.mark.parametrize("invalid", [
    {"schema": SCHEMA, "nonempty_rows": "true"},
    {"schema": SCHEMA, "matrix": "layers/../X"},
    {"schema": SCHEMA, "unknown": "yes"},
    {"schema": SCHEMA, "spatial": {"key": "spatial", "dimensions": True}},
    {"schema": SCHEMA, "value_domain": ["counts"]},
])
def test_contract_validation(invalid):
    with pytest.raises(ValueError):
        validate_contract(invalid)


def test_manifest_tamper_missing_and_path_traversal(tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    a.write_bytes(b"first")
    b.write_bytes(b"second")
    mf = build_manifest(tmp_path, ["a", "b"])
    assert verify_manifest(tmp_path, mf)["status"] == "PASS"
    a.write_bytes(b"firST")
    b.unlink()
    r = verify_manifest(tmp_path, mf)
    assert r["changed"] == 1 and r["missing"] == 1
    with pytest.raises(ValueError):
        build_manifest(tmp_path, ["../external"])
    with pytest.raises(ValueError):
        build_manifest(tmp_path, ["a", "a"])


def test_cli_exit_and_no_overwrite(tmp_path):
    path = tmp_path / "in.h5ad"
    write(path)
    script = Path(__file__).resolve().parent.parent / "omics_preflight.py"
    out = tmp_path / "report.json"
    before = file_sha256(path)
    cmd = [sys.executable, str(script), "check", str(path), "--output", str(out)]
    assert subprocess.run(cmd, capture_output=True).returncode == 0
    assert json.loads(out.read_text())["status"] == "PASS"
    assert subprocess.run(cmd, capture_output=True).returncode == 3
    assert file_sha256(path) == before


def test_inconsistent_untrusted_shape_fails_before_sparse_scan(tmp_path):
    p = tmp_path / "badshape.h5ad"
    write(p, encoding="csr")
    with h5py.File(p, "r+") as f:
        f["X"].attrs["shape"] = [10**11, 3]
    assert codes(audit(p, {"schema": SCHEMA, "nonempty_rows": True})) == {"AXIS_SHAPE"}


def test_manual_coordinate_hash_requires_obs_binding():
    with pytest.raises(ValueError):
        validate_contract({"schema": SCHEMA, "spatial": {"key": "spatial", "dimensions": 2, "sha256": "0"*64}})


def test_nullable_string_axis_encoding(tmp_path):
    """AnnData 0.13/pandas 3 can encode even non-missing axes as nullable strings."""
    p = tmp_path / "nullable.h5ad"
    write(p)
    reference = audit(p)
    with h5py.File(p, "r+") as f:
        for axis in ("obs", "var"):
            g = f[axis]
            values = g["_index"][:]
            del g["_index"]
            n = g.create_group("_index")
            n.attrs["encoding-type"] = "nullable-string-array"
            n.attrs["encoding-version"] = "0.1.0"
            n.create_dataset("values", data=values, dtype=h5py.string_dtype("utf-8"))
            n.create_dataset("mask", data=np.zeros(len(values), dtype=bool))
    actual = audit(p)
    assert actual["status"] == "PASS"
    assert actual["identity"] == reference["identity"]
    with h5py.File(p, "r+") as f:
        f["obs/_index/mask"][0] = True
    assert audit(p)["status"] == "FAIL"
