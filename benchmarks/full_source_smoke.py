#!/usr/bin/env python3
"""Independent whole-source format sanity checks; no fault injection or model inference."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import tempfile
import time
from run_benchmark import (prepare_downloads, load_pbmc, load_visium, write_case,
                           contract, run_method, METHODS, SOURCES)

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--public-data", type=Path, required=True)
    p.add_argument("--download", action="store_true")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    prepare_downloads(a.public_data, a.download)
    result = {"purpose": "whole-source clean-data sanity and scale smoke; no natural-failure rate estimate",
              "sources": SOURCES, "runs": []}
    with tempfile.TemporaryDirectory(prefix="omics-full-sources-") as td:
        path = Path(td)/"source.h5ad"
        for name, loader in (("pbmc3k", load_pbmc), ("visium_mouse_anterior", load_visium)):
            block = loader(a.public_data)
            write_case(path, block, "clean_csr")
            row = {"source": name, "shape": list(block[0].shape), "stored_values": int(block[0].nnz),
                   "h5ad_bytes": path.stat().st_size}
            try:
                c = contract(path, block[3] is not None)
                row["methods"] = {}
                for method in METHODS:
                    t = time.perf_counter()
                    r = run_method(path, c, method)
                    row["methods"][method] = {**r, "elapsed_ms": (time.perf_counter()-t)*1000}
            except ValueError as e:
                row["contract_failure"] = str(e)
            result["runs"].append(row)
            path.unlink()
            del block
    a.out.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result["runs"], indent=2))

if __name__ == "__main__":
    main()
