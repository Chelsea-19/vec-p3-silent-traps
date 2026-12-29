# Specifications and limitations

A contract is a local JSON file with `schema: "omics-preflight/v1"`. Unspecified options are not inferred. Use a **trusted** reference to freeze a contract, never the suspect candidate. An exact shape/axis digest is appropriate only when the task requires exact order and membership. If the task permits free sampling, omit the expected shape or observation identity only as its documented requirements permit.

|Field|Meaning|
|---|---|
|`matrix`|`X` (default), `layers/<key>`, or `raw/X` (uses `raw/var` identifiers). Only the selected matrix is audited.|
|`value_domain`|`real` (default, finite real numeric values including signed values), `nonnegative`, or `counts` (nonnegative and integer within absolute tolerance 1e-6 for stored floating values). Cannot infer whether an integer matrix is biologically raw.|
|`shape`|Two positive integers: required exact matrix dimensions. Optional.|
|`feature_sha256`, `observation_sha256`|Optional SHA-256 of ordered textual identifiers with 8-byte little-endian length prefixes. Exact identity, not a set; bytes/strings normalized to UTF-8.|
|`nonempty_rows`|Require at least one finite nonzero stored value per row (including CSR zeros; CSC checks observed row indices). Default false. This is a storage-level check, not biological QC or a guarantee against cancellation in a signed sparse matrix.|
|`spatial`|Optional object, `key` under obsm, `dimensions`: 2 or 3, `unique`: exact distinct coordinates if true, `sha256`: immutable coordinate sequence digest only with bound observation identity. Hash canonical little-endian float64 in row order, negative zero normalized. A coordinate tolerance, unit conversion or registration is deliberately not assumed.|

Default validation checks positive matrix dimensions, unique nonempty observation/feature identifiers, finite data values, and complete CSR/CSC index/pointer invariants. HDF5 sparse shape and array lengths must agree; unsupported encodings, links, virtual/external-storage datasets and malformed layouts fail closed. It reads axis labels and pointer arrays in memory, expression values in blocks of at most one million stored scalar elements; optional exact spatial coordinate uniqueness keeps coordinates in memory. It does not require sorted/canonical SciPy sparse indices because valid sparse representations can be noncanonical.

Codes: `AXIS_SHAPE`, `EXPECTED_SHAPE`, `OBS_EMPTY_ID`, `FEATURE_EMPTY_ID`, `OBS_DUPLICATE_ID`, `FEATURE_DUPLICATE_ID`, `OBS_ORDER_MISMATCH`, `FEATURE_ORDER_MISMATCH`, `MATRIX_DTYPE`, `SPARSE_ENCODING`, `SPARSE_STRUCTURE`, `SPARSE_DTYPE`, `SPARSE_LENGTH`, `SPARSE_INDPTR`, `SPARSE_INDEX_BOUNDS`, `NONFINITE_X`, `NEGATIVE_X`, `NONINTEGER_COUNTS`, `EMPTY_ROWS`, `SPATIAL_SHAPE`, `NONFINITE_SPATIAL`, `SPATIAL_BINDING_MISMATCH`, `DUPLICATE_COORDINATES`, `UNREADABLE_OR_UNSUPPORTED`.

An artifact manifest is a **separate** contract for fixed file bytes: `manifest` freezes named regular files relative to an explicit root; `verify` returns expected/missing/changed counts. It is not a claim about expected predictions or scientific effect. Extra files outside the explicit manifest are not checked. Symlink or traversal targets are rejected. There is no network upload, automatic data correction, or clinical/biological scoring.

## Differences from official scoring

[AnnData on-disk format](https://anndata.scverse.org/en/stable/fileformat-prose.html) defines the storage contract; it does not promise a workflow's intended axis identity or data representation. [VEC published upload checks](https://virtualembryo.ai/challenge/account/submissions) specify contest-specific formatting; [VCC CLI prep](https://vcc-cli-wiki.virtualcellchallenge.org/) includes count-domain, context, labels and other requirements. Use actual official validators for an official entry; this tool is a local generic complement. The experimental `basic` comparator is internal to the benchmark, not a replacement for either official validator.
