"""Minimal fresh process for performance evaluation; imports only the method's dependencies."""
import json
import sys
import time
import warnings
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

path, contract, method = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
c = json.loads(contract.read_text())
if method == "anndata_parse":
    import anndata as ad
    t = time.perf_counter()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a = ad.read_h5ad(path, backed="r")
        try:
            status = "PASS" if tuple(a.shape) == (len(a.obs_names), len(a.var_names)) else "FAIL"
        finally:
            a.file.close()
else:
    from omics_preflight import audit
    t = time.perf_counter()
    status = audit(path, c, basic=method != "full_preflight",
                   count_aware=method == "count_aware_proxy")["status"]
print(json.dumps({"status": status, "elapsed_ms": (time.perf_counter()-t)*1000}))
