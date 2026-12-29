#!/usr/bin/env python3
"""Minimal synthetic read-only contract demonstration (no competition data)."""
from pathlib import Path
import sys
import tempfile
import json

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from omics_preflight import audit, freeze

def write(path, values):
    with h5py.File(path, "w") as f:
        f.create_dataset("X", data=np.asarray(values, dtype=float))
        for axis, names in (("obs", ["o0", "o1", "o2"]), ("var", ["g0", "g1"])):
            g = f.create_group(axis)
            g.attrs["_index"] = "_index"
            g.create_dataset("_index", data=np.array(names, dtype="S"))

def main():
    with tempfile.TemporaryDirectory() as tmp:
        clean, bad = Path(tmp) / "clean.h5ad", Path(tmp) / "bad.h5ad"
        write(clean, [[1, 3], [2, 0], [0, 4]])
        write(bad, [[1, 3], [2.5, 0], [0, 0]])
        c = freeze(clean, domain="counts", nonempty=True, bind_obs=True)
        good = audit(clean, c)
        damaged = audit(bad, c)
        baseline = audit(bad, c, basic=True)
        print(json.dumps({"clean": good["status"], "structural_proxy": baseline["status"],
                          "full_preflight": damaged["status"],
                          "diagnostics": [f["code"] for f in damaged["findings"]]}, indent=2))
        assert good["status"] == "PASS"
        assert baseline["status"] == "PASS"
        assert damaged["status"] == "FAIL"

if __name__ == "__main__":
    main()
