# Omics Preflight — read-only AnnData reliability checks

[![CI](https://github.com/Chelsea-19/vec-p3-silent-traps/actions/workflows/ci.yml/badge.svg)](https://github.com/Chelsea-19/vec-p3-silent-traps/actions/workflows/ci.yml) [![MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE) · [中文](README.zh-CN.md)

**Validate the file you intend to evaluate, before an expensive evaluation.** A file may open successfully yet violate the intended count representation, sparse-array integrity, observation order, coordinate binding, or restart artifact identity.

This repository grows out of the original Virtual Embryo Challenge diagnostic CLI. Version 0.2 adds a model-independent, read-only `omics-preflight` command for single-cell and spatial AnnData HDF5 files. It does not upload submissions, repair matrices, predict expression, or calculate biological scores. The historical `vec-trap-check` entrypoint and its four regression tests remain available.

## Quick start

Python 3.10+ (CI configured for 3.11/3.12).

```bash
git clone https://github.com/Chelsea-19/vec-p3-silent-traps.git
cd vec-p3-silent-traps
pip install .
omics-preflight check sample.h5ad
python examples/run_contract_demo.py
```

The default check has no raw-count or spatial uniqueness assumption. To test a **declared** contract against a trusted reference (for example, an unchanged sample/spot axis in an evaluation workflow):

```bash
omics-preflight freeze trusted.h5ad \
  --domain counts --nonempty-rows --bind-observations \
  --spatial-key spatial --dimensions 2 --unique-coordinates \
  --bind-coordinates --output contract.json
omics-preflight check candidate.h5ad --contract contract.json
```

Only declare count integrality, nonempty rows, coordinate uniqueness and coordinate immutability when the task genuinely requires them. For independent or generated samples, observation identity and coordinate binding may be inappropriate. Frozen shape is exact; remove the shape constraint in a reviewed contract if the task legitimately permits different observation counts. The tool never assumes RNA counts for arbitrary transformed data. See [contract semantics and codes](docs/CONTRACTS.md).

Use verified artifact hashes for restart/final-delivery consistency separately from matrix assessment:

```bash
omics-preflight manifest output predictions.h5ad receipt.json --output frozen-files.json
omics-preflight verify output frozen-files.json
```

## What is checked

| Layer | Checks |
|---|---|
| AnnData axes | selected matrix shape; nonempty, unique identifiers; exact ordered feature/observation digests if declared |
| Numeric and sparse storage | finite numeric values; CSR/CSC pointer monotonicity, endpoints, index bounds; opt-in nonnegative/integer count domain and row coverage |
| Spatial | explicit coordinate key, 2D/3D shape and finiteness; opt-in exact uniqueness and observation-ordered coordinate digest |
| Artifact | SHA-256/byte size of named files; missing/changed artifact detection; rejects path escape or symlink |
| Reporting | JSON status and machine-readable failure codes; exit 0 PASS, 2 failed checks, 3 invalid command/contract or output conflict |

The expression scan uses bounded blocks, not full dense conversion. Axis identities, sparse pointers, row flags, and optional coordinate uniqueness require memory proportional to the relevant axis or coordinate array. HDF5 is opened read-only; output JSON will not overwrite an existing file. Reports omit raw sample identifiers and expression values.

## Recorded reliability evaluation

[Protocol](benchmarks/PROTOCOL.md) · [Full report](docs/VALIDATION_REPORT.md) · [Machine-readable results](benchmarks/results_v0.2.0.json) · [Whole-source smoke](benchmarks/full_source_results_v0.2.0.json)

We injected controlled mechanical faults into six deterministic blocks each of synthetic inputs, licensed public PBMC data, and licensed public Visium mouse brain data. The two original whole-source matrices also passed the declared contract.

| Comparator | Detected fault cases (of 168) | Missed cases | False alarms (of 54 clean fixtures) |
|---|---:|---:|---:|
| AnnData backed parse alone | 0 | 168 | 0 |
| Structural format proxy | 72 | 96 | 0 |
| Count-aware structural proxy | 90 | 78 | 0 |
| Full preflight | **168** | **0** | **0** |

On the two independent public-source subsets alone, full preflight detected 108/108 injected faults, with 0/36 alarms; the count-aware proxy detected 60/108. These are controlled injected cases, **not an independent sample of natural errors** or a demonstrated contest score gain. The proxies are documented-rule subsets, not the complete official VEC service or VCC CLI. In particular, the VCC CLI already verifies raw-count integrality; that check is not claimed as new.

A separate [actual VCC CLI 0.3.0 dry-run](docs/VALIDATION_REPORT.md#actual-vcc-cli-dry-run-complementary-contracts) on fully invented data confirmed numeric checks and accepted four changes flagged by the declared nonempty-row and observation/spatial identity contract. VCC intentionally drops spatial metadata; these are complementary workflow requirements, not official-validator defects.

Benchmark and public-source smoke (data is downloaded to a local cache with verified source hashes and not included in the repository):

```bash
pip install ".[benchmark]"
python benchmarks/run_benchmark.py --public-data benchmark_cache/inputs --download --out benchmark_cache/results.json
python benchmarks/full_source_smoke.py --public-data benchmark_cache/inputs --out benchmark_cache/full_source.json
```

Both 10x sources are [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/): [PBMC 3k](https://www.10xgenomics.com/datasets/3-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0) and [Mouse Brain Serial Section 1 (Sagittal-Anterior)](https://www.10xgenomics.com/datasets/mouse-brain-serial-section-1-sagittal-anterior-1-standard-1-0-0). No raw public data, tissue images, contest data, target lists or private outputs are bundled.

## Development and legacy VEC CLI

```bash
pip install ".[test]"
python -m pytest -q
python examples/run_synthetic_demo.py
vec-trap-check --help
```

The legacy `vec_trap_check.py` is kept for compatibility with the repository's original synthetic demonstrations. Its task-specific heuristics do **not** have independent evidence of leaderboard improvements or universal memory guarantees; for generic reliability and bounded expression reading use `omics-preflight`. The newer tool is not an official challenge validator or scorer, and does not replace the [VCC CLI](https://vcc-cli-wiki.virtualcellchallenge.org/), [cell-eval2](https://github.com/ArcInstitute/cell-eval2), or [AnnData specification](https://anndata.scverse.org/en/stable/fileformat-prose.html).

MIT license. No competition entries or restricted data are published by this upgrade. Software-paper suitability depends on independent adoption/real incident evidence and comparison with applicable complete validators, not merely the fault injection results.
