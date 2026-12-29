#!/usr/bin/env python3
"""Offline comparison against vcc-cli 0.3.0 on invented, non-contest data."""
import argparse
import json
import subprocess
import tempfile
from pathlib import Path
import sys

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from omics_preflight import audit, freeze


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--vcc", required=True, help="Path to separately installed vcc-cli 0.3.0 executable")
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    executable = str(Path(args.vcc).resolve())
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        genes = [f"feature_{i:03d}" for i in range(8)]
        (folder / "genes.csv").write_text("\n".join(genes) + "\n")
        a = ad.AnnData(
            sparse.csr_matrix(np.arange(96).reshape(12, 8) % 7 + 1, dtype=np.float32),
            obs=pd.DataFrame({"target_gene": ["group_000"] * 12, "context": ["A"] * 12},
                             index=[f"obs_{i:03d}" for i in range(12)]),
            var=pd.DataFrame(index=genes),
        )
        a.obsm["spatial"] = np.column_stack([np.arange(12), np.arange(12)])
        clean = folder / "clean.h5ad"
        a.write_h5ad(clean)
        c = freeze(clean, domain="counts", nonempty=True, bind_obs=True,
                   spatial_key="spatial", unique=True, bind_coords=True)
        rows = []
        for name in ("clean", "fractional", "negative", "nonfinite", "empty_row",
                     "coordinate_duplicate", "coordinate_swap", "observation_order"):
            b = a.copy()
            if name == "fractional":
                b.X.data[0] += .25
            elif name == "negative":
                b.X.data[0] = -1
            elif name == "nonfinite":
                b.X.data[0] = np.nan
            elif name == "empty_row":
                b.X.data[:8] = 0
                b.X.eliminate_zeros()
            elif name == "coordinate_duplicate":
                b.obsm["spatial"][0] = b.obsm["spatial"][1]
            elif name == "coordinate_swap":
                b.obsm["spatial"][[0, 1]] = b.obsm["spatial"][[1, 0]]
            elif name == "observation_order":
                b = b[::-1].copy()
            path = folder / (name + ".h5ad")
            if name != "clean":
                b.write_h5ad(path)
            r = audit(path, c)
            # Custom expected genes/shape/labels are solely synthetic; no portal or credentials.
            cp = subprocess.run(
                [executable, "prep", str(path), "--genes", str(folder / "genes.csv"),
                 "--no-verify-targets", "--no-check-cell-counts", "--expected-gene-dim", "8",
                 "--contexts", "A", "--dry-run", "--json"],
                capture_output=True, text=True, timeout=60,
            )
            result = {"case": name, "full_status": r["status"],
                      "full_codes": [f["code"] for f in r["findings"]],
                      "vcc_exit": cp.returncode,
                      "vcc_stdout": cp.stdout.replace(tmp, "<fixture>").strip(),
                      "vcc_stderr": cp.stderr.replace(tmp, "<fixture>").strip()}
            rows.append(result)
            print(name, result["full_status"], cp.returncode, flush=True)
        assert not list(folder.glob("*.vcc")), "dry-run wrote package unexpectedly"
    with args.out.open("x", encoding="utf-8") as f:
        json.dump({"scope": "invented data; local dry-run; no official target/count verification; "
                            "spatial data intentionally dropped by VCC. Not a server comparison.",
                   "vcc_cli_version": "0.3.0", "cases": rows}, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
