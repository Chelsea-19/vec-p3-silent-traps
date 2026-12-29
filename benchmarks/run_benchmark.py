#!/usr/bin/env python3
"""Deterministic, format-only fault injection on synthetic and two CC BY 4.0 sources."""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import platform
import importlib.metadata
import statistics
import subprocess
import sys
import tarfile
import tempfile
import time
import urllib.request
import warnings
from collections import defaultdict
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import psutil
import scipy
from scipy import sparse
from scipy.io import mmread

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from omics_preflight import audit, freeze, file_sha256, VERSION

SOURCES = {
    "pbmc3k": {
        "page": "https://www.10xgenomics.com/datasets/3-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0",
        "license": "CC BY 4.0", "files": [
            ("pbmc3k.tar.gz", "https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz",
             "847d6ebd9a1ec9a768f2be7e40ca42cbfe75ebeb6d76a4c24167041699dc28b5")]},
    "visium_mouse_anterior": {
        "page": "https://www.10xgenomics.com/datasets/mouse-brain-serial-section-1-sagittal-anterior-1-standard-1-0-0",
        "license": "CC BY 4.0", "files": [
            ("visium_matrix.h5", "https://cf.10xgenomics.com/samples/spatial-exp/1.0.0/V1_Mouse_Brain_Sagittal_Anterior/V1_Mouse_Brain_Sagittal_Anterior_filtered_feature_bc_matrix.h5",
             "c0ed26ce191a31a49ad97fc92c84814b90c2354d838a56b6c9e4c0f35bbf9f6a"),
            ("visium_spatial.tar.gz", "https://cf.10xgenomics.com/samples/spatial-exp/1.0.0/V1_Mouse_Brain_Sagittal_Anterior/V1_Mouse_Brain_Sagittal_Anterior_spatial.tar.gz",
             "4af3314aa0a6a73c9d2ac40760e792660bc75f6122c1a83e6fb52cb646f23e27")]}
}
METHODS = ("anndata_parse", "format_proxy", "count_aware_proxy", "full_preflight")
VALID = ("clean_csr", "valid_csc", "valid_dense")
BAD = {"negative": "NEGATIVE_X", "nonfinite": "NONFINITE_X",
       "fractional": "NONINTEGER_COUNTS", "empty_row": "EMPTY_ROWS",
       "duplicate_obs": "OBS_DUPLICATE_ID", "feature_order": "FEATURE_ORDER_MISMATCH",
       "bad_pointer": "SPARSE_INDPTR", "bad_index": "SPARSE_INDEX_BOUNDS"}
SPATIAL_BAD = {"coordinate_duplicate": "DUPLICATE_COORDINATES",
               "coordinate_swap": "SPATIAL_BINDING_MISMATCH"}


def prepare_downloads(directory: Path, download: bool) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    for source in SOURCES.values():
        for name, url, sha in source["files"]:
            p = directory / name
            if not p.is_file() and download:
                tmp = p.with_suffix(p.suffix + ".tmp")
                urllib.request.urlretrieve(url, tmp)
                if file_sha256(tmp) != sha:
                    raise ValueError("download hash mismatch " + name)
                tmp.replace(p)
            if not p.is_file() or file_sha256(p) != sha:
                raise ValueError("missing or changed public source " + name)


def tar_member(archive, name):
    entry = archive.getmember(name)
    if not entry.isfile():
        raise ValueError("archive member must be regular: " + name)
    with archive.extractfile(entry) as f:
        return f.read()


def load_pbmc(directory: Path):
    with tarfile.open(directory / "pbmc3k.tar.gz") as z:
        base = "filtered_gene_bc_matrices/hg19/"
        x = mmread(io.BytesIO(tar_member(z, base + "matrix.mtx"))).T.tocsr()
        obs = tar_member(z, base + "barcodes.tsv").decode().splitlines()
        var = [v.split("\t")[0] for v in tar_member(z, base + "genes.tsv").decode().splitlines()]
    return x, obs, var, None


def load_visium(directory: Path):
    with h5py.File(directory / "visium_matrix.h5", "r") as f:
        m = f["matrix"]
        x = sparse.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]),
                              shape=tuple(m["shape"][:])).T.tocsr()
        obs = m["barcodes"].asstr()[:].tolist()
        var = m["features/id"].asstr()[:].tolist()
    with tarfile.open(directory / "visium_spatial.tar.gz") as z:
        raw = tar_member(z, "spatial/tissue_positions_list.csv").decode()
    pos = {a[0]: (float(a[-1]), float(a[-2])) for a in csv.reader(io.StringIO(raw))}
    coords = np.asarray([pos[i] for i in obs], dtype=np.float64)
    return x, obs, var, coords


def source_blocks(source, *, seeds=6):
    x, obs, var, coords = source
    shape = list(x.shape)
    # Purely engineering fixture selection; no phenotype, gene target, effect, or classifier.
    interest = np.asarray((x != 0).sum(axis=0)).ravel()
    cols = np.argsort(-interest, kind="stable")[:512]
    sub = x[:, cols].tocsr()
    sub.eliminate_zeros()
    valid = np.flatnonzero(np.diff(sub.indptr) > 0)
    shuffled = np.random.default_rng(12026).permutation(valid)
    if len(shuffled) < seeds * 256:
        raise ValueError("insufficient rows for predefined blocks")
    for seed in range(seeds):
        rows = shuffled[seed * 256:(seed + 1) * 256]
        data = sub[rows].astype(np.float32).tocsr()
        yield (data, [obs[i] for i in rows], [var[i] for i in cols],
               coords[rows].copy() if coords is not None else None)
    return shape


def synthetic_block(seed):
    rng = np.random.default_rng(6000 + seed)
    x = rng.poisson(0.5, (256, 512)).astype(np.float32)
    x[:, 0] += 1
    coords = np.column_stack((np.arange(256) % 16, np.arange(256) // 16)).astype(float)
    return sparse.csr_matrix(x), [f"c{i}" for i in range(256)], [f"g{i}" for i in range(512)], coords


def write_case(path: Path, block, case: str) -> None:
    x, obs, var, coords = block
    x = x.copy()
    obs, var = list(obs), list(var)
    coords = coords.copy() if coords is not None else None
    if case == "negative":
        x.data[0] = -1
    elif case == "nonfinite":
        x.data[0] = np.nan
    elif case == "fractional":
        x.data[0] += 0.25
    elif case == "empty_row":
        x.data[x.indptr[0]:x.indptr[1]] = 0
        x.eliminate_zeros()
    elif case == "duplicate_obs":
        obs[1] = obs[0]
    elif case == "feature_order":
        x = x[:, ::-1].tocsr()
        var = var[::-1]
    elif case == "coordinate_duplicate":
        coords[0] = coords[1]
    elif case == "coordinate_swap":
        coords[[0, 1]] = coords[[1, 0]]
    if case == "valid_csc":
        x = x.tocsc()
    elif case == "valid_dense":
        x = x.toarray()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a = ad.AnnData(x, obs=pd.DataFrame(index=pd.Index(obs, dtype=object)),
                       var=pd.DataFrame(index=pd.Index(var, dtype=object)))
        if coords is not None:
            a.obsm["spatial"] = coords
        a.write_h5ad(path)
    # Intentionally malformed sparse storage. Never materialize these as scipy matrices.
    if case in {"bad_pointer", "bad_index"}:
        with h5py.File(path, "r+") as f:
            if case == "bad_pointer":
                f["X/indptr"][1] = f["X/indptr"][2] + 1
            else:
                f["X/indices"][0] = len(var)


def run_method(path, c, method):
    if method == "anndata_parse":
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                a = ad.read_h5ad(path, backed="r")
                try:
                    shape = tuple(a.shape)
                    if shape != (len(a.obs_names), len(a.var_names)):
                        raise ValueError("axis shape")
                finally:
                    a.file.close()
            return {"status": "PASS", "codes": []}
        except Exception as e:
            return {"status": "FAIL", "codes": ["PARSE_" + type(e).__name__]}
    r = audit(path, c, basic=method != "full_preflight",
              count_aware=method == "count_aware_proxy")
    return {"status": r["status"], "codes": [f["code"] for f in r["findings"]]}


def contract(path, spatial):
    return freeze(path, domain="counts", nonempty=True, bind_obs=True,
                  spatial_key="spatial" if spatial else None,
                  unique=spatial, bind_coords=spatial)


def _case_result(path, c, method, label, seed, case, expected):
    before = time.perf_counter()
    try:
        out = run_method(path, c, method)
        crash = False
    except Exception as e:
        out = {"status": "CRASH", "codes": [type(e).__name__]}
        crash = True
    elapsed = (time.perf_counter() - before) * 1000
    return {"source": label, "seed": seed, "case": case, "fault": expected is not None,
            "expected_full_code": expected, "method": method, "status": out["status"],
            "codes": out["codes"], "exact_full_code": expected in out["codes"] if expected and method == "full_preflight" else None,
            "elapsed_ms": elapsed, "crash": crash}


def aggregate(rows):
    result = {}
    for group_name, group_fn in (("overall", lambda _: "all"),
                                 ("by_source", lambda x: x["source"]),
                                 ("by_fault", lambda x: x["case"])):
        groups = defaultdict(list)
        for x in rows:
            groups[(group_fn(x), x["method"])].append(x)
        result[group_name] = {}
        for (g, meth), a in groups.items():
            tp = sum(x["fault"] and x["status"] == "FAIL" for x in a)
            fn = sum(x["fault"] and x["status"] == "PASS" for x in a)
            fp = sum(not x["fault"] and x["status"] == "FAIL" for x in a)
            tn = sum(not x["fault"] and x["status"] == "PASS" for x in a)
            result[group_name].setdefault(g, {})[meth] = {
                "tp": tp, "fn": fn, "fp": fp, "tn": tn,
                "crashes": sum(x["crash"] for x in a),
                "miss_rate": fn / (tp + fn) if tp + fn else None,
                "false_alarm_rate": fp / (fp + tn) if fp + tn else None,
                "median_ms": statistics.median(x["elapsed_ms"] for x in a)}
    return result


def make_stress(path):
    n, p, k = 100_000, 10_000, 12
    indptr = np.arange(0, (n + 1) * k, k, dtype=np.int64)
    ix = ((np.arange(n, dtype=np.int64)[:, None] * 37
           + np.arange(k, dtype=np.int64)[None, :]) % p).astype(np.int32).ravel()
    x = sparse.csr_matrix((np.ones(n * k, dtype=np.float32), ix, indptr), shape=(n, p))
    block = (x, [f"c{i}" for i in range(n)], [f"g{i}" for i in range(p)], None)
    write_case(path, block, "clean_csr")


def perf(path, c, label, directory):
    m = directory / (label + ".json")
    m.write_text(json.dumps(c))
    rows = []
    # Sample actual child RSS. ru_maxrss can inherit the heavyweight parent's high-water mark
    # through fork/exec, and importing AnnData in all workers would mask core-tool memory use.
    for method in METHODS:
        for rep in range(3):
            before = time.perf_counter()
            proc = subprocess.Popen([sys.executable, str(Path(__file__).with_name("measure_worker.py")),
                                     str(path), str(m), method], stdout=subprocess.PIPE,
                                    stderr=subprocess.PIPE, text=True)
            child = psutil.Process(proc.pid)
            peak = 0
            while proc.poll() is None:
                try:
                    peak = max(peak, child.memory_info().rss)
                except psutil.Error:
                    pass
                time.sleep(0.005)
            stdout, stderr = proc.communicate()
            if proc.returncode:
                raise RuntimeError("performance worker failed: " + stderr[-500:])
            res = json.loads(stdout)
            rows.append({"source": label, "method": method, "rep": rep, **res,
                         "process_elapsed_ms": (time.perf_counter()-before)*1000,
                         "sampled_peak_rss_mib": peak/(1024**2), "rss_sample_interval_ms": 5})
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--public-data", type=Path, required=True)
    p.add_argument("--download", action="store_true")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--skip-perf", action="store_true")
    a = p.parse_args()
    prepare_downloads(a.public_data, a.download)
    pb = load_pbmc(a.public_data)
    vs = load_visium(a.public_data)
    full_shapes = {"pbmc3k": list(pb[0].shape), "visium_mouse_anterior": list(vs[0].shape)}
    samples = {"synthetic": (synthetic_block(i) for i in range(6)),
               "pbmc3k": source_blocks(pb), "visium_mouse_anterior": source_blocks(vs)}
    rows, perf_rows = [], []
    with tempfile.TemporaryDirectory(prefix="omics-benchmark-") as td:
        d = Path(td)
        for label, blocks in samples.items():
            for seed, block in enumerate(blocks):
                path = d / "case.h5ad"
                write_case(path, block, "clean_csr")
                spatial = block[3] is not None
                c = contract(path, spatial)
                if label == "visium_mouse_anterior" and seed == 0 and not a.skip_perf:
                    perf_rows.extend(perf(path, c, "visium_256x512", d))
                faults = {**BAD, **(SPATIAL_BAD if spatial else {})}
                for case in [*VALID, *faults]:
                    write_case(path, block, case)
                    for method in METHODS:
                        rows.append(_case_result(path, c, method, label, seed, case, faults.get(case)))
                path.unlink()
            print("Completed", label, file=sys.stderr, flush=True)
        if not a.skip_perf:
            stress = d / "stress.h5ad"
            make_stress(stress)
            c = contract(stress, False)
            perf_rows.extend(perf(stress, c, "synthetic_100k_by_10k", d))
    result = {"protocol": "v1.0a", "software": {"omics_preflight": VERSION,
              "python": platform.python_version(), "numpy": np.__version__, "h5py": h5py.__version__,
              "scipy": scipy.__version__, "anndata": importlib.metadata.version("anndata"),
              "pandas": pd.__version__, "psutil": psutil.__version__, "platform": platform.platform()},
              "public_sources": SOURCES, "public_source_shapes": full_shapes,
              "block_shape": [256, 512], "blocks_per_source": 6,
              "metrics": aggregate(rows), "cases": rows, "performance": perf_rows}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps(result["metrics"]["overall"], indent=2))


if __name__ == "__main__":
    main()
