# Reliability benchmark protocol (v1.0, local 2026-12-29)

## Question and scope
Given an AnnData file and an explicit, trusted data contract, can the tool detect mechanical corruption or contract drift that a structural gate misses? This is **not** a biological endpoint or leaderboard benchmark. Faults are deliberately injected on independent licensed source matrices, not collected natural incident rates. No challenge data, model predictions, target identities, scoring secrets, or tissue images are shipped.

## Sources
- Synthetic matrices (three or more independently seeded fixtures; no real biology).
- 10x Genomics [3k PBMC 1.1.0](https://www.10xgenomics.com/datasets/3-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0), CC BY 4.0.
- 10x Genomics [Mouse Brain Serial Section 1, Sagittal-Anterior 1.0.0](https://www.10xgenomics.com/datasets/mouse-brain-serial-section-1-sagittal-anterior-1-standard-1-0-0), CC BY 4.0. Only filtered counts and the coordinate table are used.

Raw input hashes and official URLs are pinned in the runner. For each public source, rank columns by observed nonzero entries (stable order for ties), take 512 columns, and split a fixed-seed row permutation of nonempty rows into six disjoint 256-row blocks. This purely engineering subset preserves the clean nonempty-row contract; no biological interpretation is made. One source/donor is not six independent biological studies. Synthetic blocks use the same dimensions. Spatial coordinates are only bound for spatial source and synthetic spatial cases.

## Comparators
1. **AnnData backed parse:** independent library attempts to open the file in backed read-only mode and reads only axis length metadata. It is a parse gate, not a full validation or scoring implementation.
2. **Structural format proxy:** shape, axis length/identity/uniqueness, real dtype, finite/nonnegative matrix values where declared, and coordinates' shape/finite values. This includes stricter identifier checks and explicit frozen axis identity than bare parse. The rule subset is motivated by [VEC published upload checks](https://virtualembryo.ai/challenge/account/submissions), adapted to generic 2D/3D data. It is **not** the actual VEC server.
3. **Count-aware structural proxy:** also verifies the raw-count integer condition, a documented part of [VCC CLI prep](https://vcc-cli-wiki.virtualcellchallenge.org/), which itself already does extensive competition-specific checks. This proxy does not implement the complete VCC CLI or its label/group/count constraints.
4. **Full preflight:** additionally checks complete sparse index/pointer integrity, nonempty rows when requested, explicit coordinate uniqueness and observation-bound coordinate identity. Artifact manifest checks are separate and not used to detect errors in unknown predictions.

The same trusted contract, including exact axis order and shape, is supplied to both structural proxies and full preflight.

## Fixed cases per block
Valid: untouched CSR; same values stored CSC; same values stored dense. Bad: negative; nonfinite; fractional under the count contract; empty row; duplicated observation ID; feature order changed; sparse pointer corruption; sparse index out of bounds. Spatial sources additionally: duplicate coordinate; swapped coordinate rows. No selection on model or baseline output. Faults outside this list, or without a declared reference, are not claimed.

## Endpoints
- Case-level true positive (FAIL on corrupted), false negative (PASS on corrupted), false positive (FAIL on clean), true negative; per-source and per-fault counts. Any exception is captured as FAIL only for the **parse** comparator; full/proxy crashes are separately counted and invalidate that run. The exact intended error code is checked for full preflight as a second endpoint.
- Wall-clock milliseconds for audit calls (not file generation, import, or network). Same files, warm local cache, no GPU. Cases ordered deterministically; performance is descriptive, not a formal significance claim.
- Three fresh processes per method on a representative clean public-scale block and a synthetic sparse stress file (100,000 rows × 10,000 columns, 12 stored values/row); report median wall time and peak process RSS. No full dense conversion of the stress matrix.
- Deterministic synthetic artifact tamper/missing tests verify SHA-256 integrity independent of prediction content.

Report every case including failed and valid runs. No confidence interval pretending injected copies are independent studies. This benchmark supports a software prototype, not a publication-ready claim of universal real-world fault coverage.

**Instrumentation amendment v1.0a:** The first execution used worker `ru_maxrss` values, which were implausibly identical because the worker inherited the heavyweight parent's RSS high-water mark and loaded AnnData for every comparator. Replaced it with 5 ms sampling of fresh subprocess RSS via psutil; workers import only the evaluated method's dependencies. RSS is a sampled lower bound on peak, and wall time excludes import (total process time is also saved). No detection cases, sources, clean controls, rules, or success criteria changed.
