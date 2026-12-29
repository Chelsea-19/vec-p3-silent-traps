# Reliability evaluation, v0.2.0

## Design

Protocol [v1.0a](../benchmarks/PROTOCOL.md): 18 source blocks, 6 per source. Each block contains 3 clean representations and 8 mechanical fault classes; the two spatial sources include 2 more classes. The 222 distinct files were evaluated by all four methods. The injections and clean controls are deterministic; all cases, including failures, remain in [machine-readable results](../benchmarks/results_v0.2.0.json).

The sources are synthetic, 10x PBMC 3k (2700 × 32738), and 10x Visium mouse-brain sagittal anterior (2696 × 31053). Public-source extraction uses selected 512 columns and disjoint 256-row blocks for engineering reproducibility, not biological inference. Each data provider's [license](https://creativecommons.org/licenses/by/4.0/) and exact download SHA-256 is recorded in the runner. See the [PBMC page](https://www.10xgenomics.com/datasets/3-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0) and [Visium page](https://www.10xgenomics.com/datasets/mouse-brain-serial-section-1-sagittal-anterior-1-standard-1-0-0).

## Detection by source

|Source|Method|TP|FN|FP|TN|Miss rate|False-alarm rate|
|---|---|---:|---:|---:|---:|---:|---:|
|synthetic|AnnData backed parse|0|60|0|18|100.0%|0.0%|
|synthetic|Structural proxy|24|36|0|18|60.0%|0.0%|
|synthetic|Count-aware structural proxy|30|30|0|18|50.0%|0.0%|
|synthetic|Full preflight|60|0|0|18|0.0%|0.0%|
|pbmc3k|AnnData backed parse|0|48|0|18|100.0%|0.0%|
|pbmc3k|Structural proxy|24|24|0|18|50.0%|0.0%|
|pbmc3k|Count-aware structural proxy|30|18|0|18|37.5%|0.0%|
|pbmc3k|Full preflight|48|0|0|18|0.0%|0.0%|
|visium_mouse_anterior|AnnData backed parse|0|60|0|18|100.0%|0.0%|
|visium_mouse_anterior|Structural proxy|24|36|0|18|60.0%|0.0%|
|visium_mouse_anterior|Count-aware structural proxy|30|30|0|18|50.0%|0.0%|
|visium_mouse_anterior|Full preflight|60|0|0|18|0.0%|0.0%|

## Fault coverage

|Injected class|Cases|Parse detects|Format detects|Count-aware detects|Full detects|
|---|---:|---:|---:|---:|---:|
|negative|18|0|18|18|18|
|nonfinite|18|0|18|18|18|
|fractional|18|0|0|18|18|
|empty_row|18|0|0|0|18|
|duplicate_obs|18|0|18|18|18|
|feature_order|18|0|18|18|18|
|bad_pointer|18|0|0|0|18|
|bad_index|18|0|0|0|18|
|coordinate_duplicate|12|0|0|0|12|
|coordinate_swap|12|0|0|0|12|

Full preflight detected 168/168 injected errors with 168/168 intended diagnostic codes, 0/54 false alarms and no crashes. The count-aware proxy already handles fractional raw counts; the incremental 78 cases are empty rows, sparse pointer and index invalidity, and coordinate duplication/binding errors under explicit contracts. This is not an estimate of real fault prevalence.

## Whole-source clean-data checks

|Public source|Shape|Stored values|Full PASS?|Full audit ms (one run)|
|---|---|---:|---|---:|
|pbmc3k|2700 × 32738|2,286,884|PASS|219.5|
|visium_mouse_anterior|2696 × 31053|15,319,170|PASS|574.9|

These whole-source H5AD files are storage conversions of the filtered 10x files, not biological preprocessing or new ground truth. No faults were injected in this smoke check. [Whole-source output](../benchmarks/full_source_results_v0.2.0.json).

## Cost

Case-level median audit time across 222 files (generation/import excluded):

|Method|Median ms|
|---|---:|
|AnnData backed parse|10.32|
|Structural proxy|6.67|
|Count-aware structural proxy|6.94|
|Full preflight|8.94|

Fresh worker processes, three repeats; median per-method audit time and sampled peak RSS (5 ms polling), includes actual method-specific imports in RSS. The synthetic stress matrix has 100,000 × 10,000 logical elements with 1.2 million stored values, without dense materialization.

|Input|Method|Audit ms|Sampled peak MiB|
|---|---|---:|---:|
|visium_256x512|AnnData backed parse|47.93|132.38|
|visium_256x512|Structural proxy|23.55|40.68|
|visium_256x512|Count-aware structural proxy|31.44|41.27|
|visium_256x512|Full preflight|39.05|42.77|
|synthetic_100k_by_10k|AnnData backed parse|345.83|161.53|
|synthetic_100k_by_10k|Structural proxy|245.50|68.15|
|synthetic_100k_by_10k|Count-aware structural proxy|294.37|75.86|
|synthetic_100k_by_10k|Full preflight|387.30|90.33|

All stress-run methods completed without errors. Times are descriptive measurements in shared Linux CPU infrastructure, not a latency SLA or claims of statistical superiority. RSS is a sampled lower bound; transient peaks may be missed. The full-file smoke and stress check demonstrate bounded storage reading, not a guarantee for every possible file.

## Actual VCC CLI dry-run: complementary contracts

We additionally executed the published `vcc-cli==0.3.0` local `prep --dry-run` on a 12 × 8 wholly invented count matrix and seven controlled changes. We provided invented reference gene names and one invented context/group. Official target and per-target cell-count verification were disabled because there were no contest targets or files; all other configured checks, including raw-count integrality, were retained. No submission, authentication or network call occurred during prep. The full preflight used a predeclared nonempty-count, unique-coordinate and fixed observation/coordinate identity contract.

|Fixture|VCC CLI exit|Full preflight|
|---|---:|---|
|Clean|0|PASS|
|Fractional counts|1|FAIL|
|Negative counts|1|FAIL|
|Nonfinite counts|1|FAIL|
|Empty row|0|FAIL|
|Duplicate coordinates|0|FAIL|
|Swapped coordinates|0|FAIL|
|Observation order changed|0|FAIL|

The actual CLI rejected the three numeric faults. The four additional flags are **contract violations for workflows that require those invariants**, not demonstrated defects in the VCC protocol. VCC intentionally drops spatial metadata, and its own task may permit reordering or empty rows. This narrow synthetic test cannot establish how the full challenge server behaves. See [reproduction script](../benchmarks/vcc_dry_run_smoke.py) and [recorded output](../benchmarks/vcc_dry_run_results_v0.2.0.json).

During this comparison a newer AnnData/pandas nullable-string axis serialization was found to be unsupported in the initial implementation; support and regression coverage were added, with missing identifiers still rejected. The original injected cases and ground-truth labels were not changed.

## What is and is not established

- Added deterministic data contracts and file identity checks, without data modification, scoring, or model inference. The VCC project's earlier generic bounded-count and artifact-hash audit ideas were reimplemented without importing contest data or target-specific rules.
- Both proxies are implemented rule subsets, not executions of the actual official submission servers/CLI. The separate dry-run below tests the actual local CLI on invented inputs. VCC already checks raw-count integrality and other competition conditions. The parse comparator is not intended to be a validator.
- Faults are deliberately injected to measure specified detector behavior. Eighteen blocks do not mean eighteen biological studies. We have not demonstrated true prevalence, independent natural failure discovery, score gains, or efficacy after repair.
- Coordinate binding, unique coordinates and nonempty rows are meaningful only when they are explicitly required by a workflow contract. A perfectly valid generated output may violate an inappropriate reference contract.
- Next scientific validation should be preregistered on naturally occurring, public or authorized failure incidents annotated independently of this tool; compare applicable complete validators and obtain external reproduction. This release is a useful software foundation, not a claim of journal readiness.

## Reproduce

```bash
pip install -r benchmarks/requirements-lock.txt
pip install -e . --no-deps
python -m pytest -q
python benchmarks/run_benchmark.py --public-data benchmark_cache/inputs --download --out benchmark_cache/results.json
python benchmarks/full_source_smoke.py --public-data benchmark_cache/inputs --out benchmark_cache/full_source.json
```

Local run environment: omics_preflight=0.2.0, python=3.12.16, numpy=2.3.5, h5py=3.16.0, scipy=1.18.1, anndata=0.13.5, pandas=3.1.2, psutil=7.2.2, platform=Linux-6.18.64-x86_64-with-glibc2.41.
