#!/usr/bin/env python3
"""Read-only AnnData submission preflight: explicit data contracts, not a biological scorer."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path, PurePosixPath
from typing import Any

import h5py
import numpy as np

VERSION = "0.2.0"
SCHEMA = "omics-preflight/v1"
BLOCK_ITEMS = 1_000_000
DOMAIN = {"real", "nonnegative", "counts"}
C_KEYS = {"schema", "matrix", "shape", "value_domain", "feature_sha256",
          "observation_sha256", "nonempty_rows", "spatial"}
S_KEYS = {"key", "dimensions", "unique", "sha256"}


def _text(x: Any) -> str:
    return x.decode("utf-8", errors="strict") if isinstance(x, bytes) else str(x)


def _sha(x: Any) -> bool:
    return isinstance(x, str) and len(x) == 64 and all(c in "0123456789abcdef" for c in x)


def _matrix_name(x: Any) -> bool:
    return isinstance(x, str) and (x in {"X", "raw/X"} or (
        x.startswith("layers/") and len(x.split("/")) == 2
        and x.split("/")[1] not in {"", ".", ".."}))


def _safe_key(x: Any) -> bool:
    return isinstance(x, str) and x not in {"", ".", ".."} and "/" not in x and "\\" not in x


def validate_contract(c: Any) -> dict[str, Any]:
    if not isinstance(c, dict) or set(c) - C_KEYS or c.get("schema") != SCHEMA:
        raise ValueError("invalid contract schema or unknown fields")
    if not _matrix_name(c.get("matrix", "X")):
        raise ValueError("matrix must be X, raw/X, or layers/<key>")
    domain = c.get("value_domain", "real")
    if not isinstance(domain, str) or domain not in DOMAIN:
        raise ValueError("value_domain must be real, nonnegative, or counts")
    if "nonempty_rows" in c and type(c["nonempty_rows"]) is not bool:
        raise ValueError("nonempty_rows must be boolean")
    if "shape" in c and (not isinstance(c["shape"], list) or len(c["shape"]) != 2
                         or any(type(v) is not int or v <= 0 for v in c["shape"])):
        raise ValueError("shape must be two positive integers")
    for name in ("feature_sha256", "observation_sha256"):
        if name in c and not _sha(c[name]):
            raise ValueError(f"{name} must be a lowercase SHA-256")
    if "spatial" in c:
        s = c["spatial"]
        if not isinstance(s, dict) or set(s) - S_KEYS or not _safe_key(s.get("key")):
            raise ValueError("invalid spatial contract")
        if type(s.get("dimensions")) is not int or s["dimensions"] not in (2, 3):
            raise ValueError("spatial.dimensions must be 2 or 3")
        if "unique" in s and type(s["unique"]) is not bool:
            raise ValueError("spatial.unique must be boolean")
        if "sha256" in s:
            if not _sha(s["sha256"]):
                raise ValueError("spatial.sha256 must be a lowercase SHA-256")
            if "observation_sha256" not in c:
                raise ValueError("binding coordinates requires bound observation order")
    return c


def file_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def axis_digest(values: list[str]) -> str:
    """Canonical length-prefixed UTF-8 sequence, independent of string storage dtype."""
    h = hashlib.sha256()
    for value in values:
        b = value.encode("utf-8")
        h.update(len(b).to_bytes(8, "little"))
        h.update(b)
    return h.hexdigest()


def _node(f: h5py.Group, path: str) -> Any:
    """Never follow external or soft links or virtual/external-storage datasets."""
    node = f
    for name in path.split("/"):
        if not isinstance(node, h5py.Group):
            raise ValueError("expected an HDF5 group")
        link = node.get(name, getlink=True)
        if not isinstance(link, h5py.HardLink):
            raise ValueError("missing element or unsupported external/soft link: " + path)
        node = node[name]
    if isinstance(node, h5py.Dataset) and (node.is_virtual or node.external):
        raise ValueError("unsupported virtual/external storage: " + path)
    return node


def _axis(f: h5py.File, name: str) -> list[str]:
    group = _node(f, name)
    if not isinstance(group, h5py.Group):
        raise ValueError("axis is not a group: " + name)
    key = _text(group.attrs.get("_index", "_index"))
    if not _safe_key(key):
        raise ValueError("invalid axis index name")
    n = _node(f, name + "/" + key)
    if isinstance(n, h5py.Group) and _text(n.attrs.get("encoding-type", "")) == "nullable-string-array":
        values = _node(f, name + "/" + key + "/values")[:]
        mask = _node(f, name + "/" + key + "/mask")[:]
        if values.ndim != 1 or mask.shape != values.shape or mask.dtype.kind != "b" or mask.any():
            raise ValueError("invalid or missing nullable-string axis identifiers")
    elif isinstance(n, h5py.Group):
        codes = _node(f, name + "/" + key + "/codes")[:]
        cats = _node(f, name + "/" + key + "/categories")[:]
        if (codes.ndim != 1 or cats.ndim != 1 or codes.dtype.kind not in "iu"
                or (codes < 0).any() or (codes >= len(cats)).any()):
            raise ValueError("invalid or missing categorical axis identifiers")
        values = cats[codes]
    elif isinstance(n, h5py.Dataset) and n.ndim == 1:
        values = n[:]
    else:
        raise ValueError("axis index must be one-dimensional")
    if any(x is None or isinstance(x, (float, np.floating)) and not np.isfinite(x) for x in values):
        raise ValueError("axis contains missing or nonfinite identifiers")
    return [_text(x) for x in values]


def _numeric(ds: Any) -> bool:
    return isinstance(ds, h5py.Dataset) and ds.dtype.kind in "biuf"


def _shape(node: Any) -> tuple[int, int]:
    raw = node.shape if isinstance(node, h5py.Dataset) else node.attrs.get("shape", ())
    if len(raw) != 2 or any(not isinstance(v, (int, np.integer)) or v < 0 for v in raw):
        raise ValueError("matrix shape must have two nonnegative integer dimensions")
    return int(raw[0]), int(raw[1])


class Report:
    def __init__(self) -> None:
        self.findings: list[dict[str, Any]] = []
        self.metrics: dict[str, Any] = {}
        self.identity: dict[str, str] = {}

    def error(self, code: str, message: str, **details: Any) -> None:
        self.findings.append({"code": code, "severity": "ERROR", "message": message, **details})

    def as_dict(self) -> dict[str, Any]:
        return {"schema": SCHEMA, "tool_version": VERSION,
                "status": "FAIL" if self.findings else "PASS",
                "findings": self.findings, "metrics": self.metrics, "identity": self.identity}


def _matrix_audit(f: h5py.File, matrix: str, shape: tuple[int, int],
                  c: dict, r: Report, basic: bool, count_aware: bool) -> None:
    nrows, ncols = shape
    node = _node(f, matrix)
    domain = c.get("value_domain", "real")
    finite_bad = neg = fractional = nnz = 0
    vmin, vmax = math.inf, -math.inf
    active = np.zeros(nrows, dtype=bool) if c.get("nonempty_rows") and not basic else None

    def accumulate(v: np.ndarray) -> np.ndarray:
        nonlocal finite_bad, neg, fractional, nnz, vmin, vmax
        finite = np.isfinite(v)
        good = v[finite]
        finite_bad += int(v.size - good.size)
        nonzero = finite & (v != 0)
        nnz += int(np.count_nonzero(nonzero))
        if good.size:
            vmin = min(vmin, float(good.min()))
            vmax = max(vmax, float(good.max()))
            if domain in {"nonnegative", "counts"}:
                neg += int(np.count_nonzero(good < 0))
            if domain == "counts" and (not basic or count_aware) and good.dtype.kind == "f":
                fractional += int(np.count_nonzero(np.abs(good - np.rint(good)) > 1e-6))
        return nonzero

    if isinstance(node, h5py.Dataset):
        if not _numeric(node):
            r.error("MATRIX_DTYPE", "matrix must contain real numeric values")
            return
        r.metrics["storage"] = "dense"
        row_step = max(1, min(nrows or 1, BLOCK_ITEMS // max(1, min(ncols, BLOCK_ITEMS))))
        col_step = max(1, min(ncols or 1, BLOCK_ITEMS // row_step))
        for i in range(0, nrows, row_step):
            end = min(i + row_step, nrows)
            for j in range(0, ncols, col_step):
                a = node[i:end, j:min(j + col_step, ncols)]
                present = accumulate(a)
                if active is not None:
                    active[i:end] |= present.any(axis=1)
    else:
        encoding = _text(node.attrs.get("encoding-type", ""))
        if encoding not in {"csr_matrix", "csc_matrix"}:
            r.error("SPARSE_ENCODING", "supported sparse encodings are CSR and CSC")
            return
        r.metrics["storage"] = encoding[:3]
        data, indices, indptr = (_node(f, matrix + "/" + key) for key in ("data", "indices", "indptr"))
        if not all(isinstance(x, h5py.Dataset) and x.ndim == 1 for x in (data, indices, indptr)):
            r.error("SPARSE_STRUCTURE", "sparse arrays must be one-dimensional")
            return
        if not _numeric(data) or indices.dtype.kind not in "iu" or indptr.dtype.kind not in "iu":
            r.error("SPARSE_DTYPE", "sparse data must be numeric and index arrays integral")
            return
        major = nrows if encoding == "csr_matrix" else ncols
        minor = ncols if encoding == "csr_matrix" else nrows
        nstored = len(data)
        if len(indices) != nstored or len(indptr) != major + 1:
            r.error("SPARSE_LENGTH", "sparse array lengths disagree with shape or storage")
            return
        r.metrics["stored_values"] = nstored
        ptr = None
        ptr_ok = True
        if not basic:
            ptr = indptr[:]
            # Compare unsigned pointers before casting to avoid wraparound.
            ptr_ok = (len(ptr) > 0 and ptr[0] == 0 and ptr[-1] == nstored
                      and bool(np.all(ptr[1:] >= ptr[:-1])))
            if not ptr_ok:
                r.error("SPARSE_INDPTR", "pointer endpoints or monotonicity are invalid")
            else:
                ptr = ptr.astype(np.int64, copy=False)
        bad_indices = 0
        for i in range(0, nstored, BLOCK_ITEMS):
            stop = min(i + BLOCK_ITEMS, nstored)
            val = data[i:stop]
            nz = accumulate(val)
            if not basic:
                ix = indices[i:stop]
                index_ok = (ix >= 0) & (ix < minor)
                bad_indices += int(np.count_nonzero(~index_ok))
                if active is not None and ptr_ok:
                    if encoding == "csr_matrix":
                        if nz.any():
                            rr = np.searchsorted(ptr, np.arange(i, stop, dtype=np.int64)[nz], side="right") - 1
                            active[rr] = True
                    else:
                        active[ix[nz & index_ok].astype(np.int64)] = True
        if bad_indices:
            r.error("SPARSE_INDEX_BOUNDS", "sparse indices outside legal dimension", count=bad_indices)
        if not ptr_ok or bad_indices:
            active = None  # do not report misleading row coverage after invalid sparse structure
    r.metrics.update({"nonfinite_stored_values": finite_bad, "negative_stored_values": neg,
                      "fractional_stored_values": fractional, "nonzero_stored_values": nnz,
                      "min_stored_finite": None if vmin == math.inf else vmin,
                      "max_stored_finite": None if vmax == -math.inf else vmax})
    if finite_bad:
        r.error("NONFINITE_X", "matrix contains NaN or infinity", count=finite_bad)
    if neg:
        r.error("NEGATIVE_X", "matrix violates declared nonnegative domain", count=neg)
    if fractional:
        r.error("NONINTEGER_COUNTS", "matrix violates declared raw-count integer domain", count=fractional)
    if active is not None:
        z = int(np.count_nonzero(~active))
        r.metrics["rows_without_finite_nonzero"] = z
        if z:
            r.error("EMPTY_ROWS", "declared nonempty-row contract violated", count=z)


def _spatial(f: h5py.File, nrows: int, spec: dict, r: Report, basic: bool) -> None:
    node = _node(f, "obsm/" + spec["key"])
    dims = spec["dimensions"]
    if not _numeric(node) or node.shape != (nrows, dims):
        r.error("SPATIAL_SHAPE", "spatial matrix must have declared n_obs × dimensions shape")
        return
    h = hashlib.sha256()
    bad = 0
    # Exact duplicate detection uses O(n_obs × dimensions) coordinates, never expression.
    pieces = [] if spec.get("unique") and not basic else None
    step = max(1, BLOCK_ITEMS // dims)
    for i in range(0, nrows, step):
        a = np.asarray(node[i:min(i + step, nrows)], dtype="<f8")
        bad += int(np.count_nonzero(~np.isfinite(a)))
        a[a == 0] = 0.0
        if not basic:
            h.update(a.tobytes(order="C"))
        if pieces is not None:
            pieces.append(a)
    if bad:
        r.error("NONFINITE_SPATIAL", "coordinates contain nonfinite values", count=bad)
        return
    r.metrics["spatial_dimensions"] = dims
    if not basic:
        digest = h.hexdigest()
        r.identity["spatial_sha256"] = digest
        if "sha256" in spec and digest != spec["sha256"]:
            r.error("SPATIAL_BINDING_MISMATCH", "coordinates differ from the frozen observation-ordered contract")
        if pieces is not None:
            a = np.concatenate(pieces, axis=0) if pieces else np.empty((0, dims))
            count = nrows - len(np.unique(a, axis=0))
            r.metrics["duplicate_coordinates"] = count
            if count:
                r.error("DUPLICATE_COORDINATES", "unique coordinate contract violated", count=count)


def audit(path: Path, contract: dict | None = None, *, basic: bool = False, count_aware: bool = False) -> dict[str, Any]:
    """Check explicit contract; basic is an evaluation-only structural comparator."""
    c = validate_contract(contract if contract is not None else {"schema": SCHEMA})
    matrix = c.get("matrix", "X")
    r = Report()
    try:
        with h5py.File(path, "r") as f:
            obs = _axis(f, "obs")
            var = _axis(f, "raw/var" if matrix == "raw/X" else "var")
            shape = _shape(_node(f, matrix))
            r.metrics["shape"] = list(shape)
            r.metrics["matrix"] = matrix
            if shape != (len(obs), len(var)) or not all(shape):
                r.error("AXIS_SHAPE", "matrix and axis lengths disagree or are empty",
                        obs=len(obs), features=len(var))
                return r.as_dict()  # do not allocate from untrusted inconsistent dimensions
            if "shape" in c and list(shape) != c["shape"]:
                r.error("EXPECTED_SHAPE", "matrix differs from the declared shape")
            for values, name, key in ((obs, "OBS", "observation_sha256"),
                                      (var, "FEATURE", "feature_sha256")):
                if any(not x or not x.strip() for x in values):
                    r.error(name + "_EMPTY_ID", "axis contains an empty identifier")
                count = len(values) - len(set(values))
                if count:
                    r.error(name + "_DUPLICATE_ID", "axis contains duplicate identifiers", count=count)
                digest = axis_digest(values)
                r.identity[key] = digest
                if key in c and c[key] != digest:
                    r.error(name + "_ORDER_MISMATCH", "axis differs from the frozen ordered identity")
            _matrix_audit(f, matrix, shape, c, r, basic, count_aware)
            if "spatial" in c:
                _spatial(f, shape[0], c["spatial"], r, basic)
    except (OSError, KeyError, TypeError, ValueError, UnicodeError, OverflowError) as e:
        # Do not echo user data, identifiers or full paths in automated reports.
        r.error("UNREADABLE_OR_UNSUPPORTED", "file could not be completely validated",
                exception_type=type(e).__name__)
    return r.as_dict()


def freeze(path: Path, *, matrix: str = "X", domain: str = "real",
           nonempty: bool = False, bind_obs: bool = False,
           spatial_key: str | None = None, dimensions: int = 2,
           unique: bool = False, bind_coords: bool = False) -> dict:
    """Freeze a trusted reference contract; never infer that a prediction should match its values."""
    c: dict[str, Any] = {"schema": SCHEMA, "matrix": matrix, "value_domain": domain,
                         "nonempty_rows": nonempty}
    if spatial_key:
        c["spatial"] = {"key": spatial_key, "dimensions": dimensions, "unique": unique}
    if bind_coords and not spatial_key:
        raise ValueError("binding coordinates requires a declared spatial key")
    if bind_coords and not bind_obs:
        raise ValueError("coordinate binding requires bound observation order")
    res = audit(path, c)
    if res["status"] != "PASS":
        raise ValueError("reference does not satisfy its declared contract: "
                         + ", ".join(x["code"] for x in res["findings"]))
    c["feature_sha256"] = res["identity"]["feature_sha256"]
    c["shape"] = res["metrics"]["shape"]
    if bind_obs:
        c["observation_sha256"] = res["identity"]["observation_sha256"]
    if bind_coords:
        c["spatial"]["sha256"] = res["identity"]["spatial_sha256"]
    return validate_contract(c)


def _within(root: Path, name: str) -> Path:
    rel = PurePosixPath(name)
    if (not name or "\\" in name or rel.is_absolute() or ".." in rel.parts
            or str(rel) != name or name == "."):
        raise ValueError("invalid relative artifact path")
    p = root / name
    if p.resolve() != root / name or not p.resolve().is_relative_to(root):
        raise ValueError("artifact path traverses a link or escapes its root")
    return p


def build_manifest(root: Path, names: list[str]) -> dict:
    root = root.resolve()
    if not names or len(names) != len(set(names)):
        raise ValueError("provide nonempty unique artifact paths")
    rows = []
    for name in sorted(names):
        p = _within(root, name)
        if not p.is_file():
            raise ValueError("expected a regular file")
        rows.append({"path": name, "size_bytes": p.stat().st_size, "sha256": file_sha256(p)})
    return {"schema": "omics-artifacts/v1", "files": rows}


def verify_manifest(root: Path, manifest: dict) -> dict:
    if not isinstance(manifest, dict) or set(manifest) != {"schema", "files"} or manifest["schema"] != "omics-artifacts/v1":
        raise ValueError("invalid artifact manifest")
    if not isinstance(manifest["files"], list) or not manifest["files"]:
        raise ValueError("artifact manifest must contain files")
    root = root.resolve()
    seen = set()
    missing = changed = 0
    for row in manifest["files"]:
        if (not isinstance(row, dict) or set(row) != {"path", "size_bytes", "sha256"}
                or not isinstance(row["path"], str) or row["path"] in seen
                or type(row["size_bytes"]) is not int or row["size_bytes"] < 0 or not _sha(row["sha256"])):
            raise ValueError("invalid or duplicate artifact entry")
        seen.add(row["path"])
        p = _within(root, row["path"])
        if not p.is_file():
            missing += 1
        elif p.stat().st_size != row["size_bytes"] or file_sha256(p) != row["sha256"]:
            changed += 1
    return {"schema": "omics-artifacts/v1", "status": "FAIL" if missing or changed else "PASS",
            "expected_files": len(seen), "missing": missing, "changed": changed}


def _json_write(value: dict, output: Path | None) -> None:
    text = json.dumps(value, indent=2, allow_nan=False) + "\n"
    if output:
        with output.open("x", encoding="utf-8") as f:
            f.write(text)
    else:
        print(text, end="")


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--version", action="version", version=VERSION)
    sub = p.add_subparsers(dest="command", required=True)
    check = sub.add_parser("check", help="audit a file; default does not assume raw counts")
    check.add_argument("file", type=Path)
    check.add_argument("--contract", type=Path)
    fr = sub.add_parser("freeze", help="make a contract from a trusted reference")
    fr.add_argument("file", type=Path)
    fr.add_argument("--matrix", default="X")
    fr.add_argument("--domain", choices=sorted(DOMAIN), default="real")
    fr.add_argument("--nonempty-rows", action="store_true")
    fr.add_argument("--bind-observations", action="store_true")
    fr.add_argument("--spatial-key")
    fr.add_argument("--dimensions", type=int, choices=(2, 3), default=2)
    fr.add_argument("--unique-coordinates", action="store_true")
    fr.add_argument("--bind-coordinates", action="store_true")
    mf = sub.add_parser("manifest", help="freeze selected artifact file hashes")
    mf.add_argument("root", type=Path)
    mf.add_argument("files", nargs="+")
    ve = sub.add_parser("verify", help="verify a frozen artifact manifest")
    ve.add_argument("root", type=Path)
    ve.add_argument("manifest", type=Path)
    for q in (check, fr, mf, ve):
        q.add_argument("--output", type=Path, help="write JSON to a new file (will not overwrite)")
    args = p.parse_args(argv)
    try:
        if args.command == "check":
            c = json.loads(args.contract.read_text(encoding="utf-8")) if args.contract else None
            out = audit(args.file, c)
        elif args.command == "freeze":
            if (args.unique_coordinates or args.bind_coordinates) and not args.spatial_key:
                raise ValueError("spatial options require --spatial-key")
            out = freeze(args.file, matrix=args.matrix, domain=args.domain,
                         nonempty=args.nonempty_rows, bind_obs=args.bind_observations,
                         spatial_key=args.spatial_key, dimensions=args.dimensions,
                         unique=args.unique_coordinates, bind_coords=args.bind_coordinates)
        elif args.command == "manifest":
            out = build_manifest(args.root, args.files)
        else:
            out = verify_manifest(args.root, json.loads(args.manifest.read_text(encoding="utf-8")))
        _json_write(out, args.output)
        return 2 if out.get("status") == "FAIL" else 0
    except (ValueError, OSError, TypeError) as e:
        p.exit(3, "omics-preflight: " + str(e) + "\n")


if __name__ == "__main__":
    raise SystemExit(main())
