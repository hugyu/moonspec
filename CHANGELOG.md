# Changelog

All notable changes to MoonSpec are documented here.
The format follows [Keep a Changelog](https://keepachangelog.com/),
and versions follow semantic versioning.

## [0.8.0] - 2026-12-27

### Added

- `score_detailed` reports one-to-one direct and shifted peak pairs, counts and per-spectrum intensity coverage. Optional symmetric mode uses a canonical greedy direction. Existing scoring signatures and defaults are unchanged.
- GNPS leave-one-out and deterministic perturbation experiments with clean and noisy top-1 results.
- Local SVG mirror plot with four example comparisons and a rebuilt JavaScript bundle.
- Little-endian 32-bit mzML floating-point arrays with and without zlib compression.

### Changed

- Cache spectrum norms and peak order during retrieval, search m/z tolerance windows by binary search, and maintain Top-K hits with a heap. Equal scores favor earlier library records.

## [0.7.0] - 2026-12-27

### Fixed

- Batch searches preprocess and index the library once per invocation.
- Modified cosine falls back to direct matching unless both precursors are finite and positive.
- MGF and MSP preserve signed charges. Integer headers and CLI top_k reject fractional and overflowing values. GNPS NAME supplies a missing MGF TITLE.
- Preprocessing, normalization and similarity ignore invalid peaks. Scaling before summation protects cosine and entropy from intensity overflow.
- Documented preprocessing differences and GNPS self-retrieval. Added six regression tests and refreshed the browser bundle.

## [0.6.0] - 2026-12-27

### Added

- `tanimoto_similarity` scores binary peak presence using one-to-one m/z
  matches within a configurable tolerance.
- `neutral_mass` estimates monoisotopic mass for common adducts from m/z
  and signed charge, with an optional ¹³C isotope correction.
- `parse_mzml` reads zlib-compressed 64-bit peak arrays. Its pure MoonBit
  decoder supports stored, fixed Huffman, and dynamic Huffman DEFLATE blocks
  and validates the zlib checksum.

## [0.5.0] - 2026-12-27

### Added

- MassBank sampling and a native MSP validation runner for parse rates,
  self-retrieval accuracy, and brute-force versus indexed timing.
- A static MGF comparison demo backed by the MoonBit JavaScript target,
  with a built-in sample and a headless Node check.

## [0.4.0] - 2026-12-27

### Added

- `parse_mzml` extracts MS2 spectra and precursor metadata from mzML with
  uncompressed Base64 little-endian 64-bit float peak arrays. It reports zlib
  compression as unsupported. The CLI accepts mzML files by extension.
- `write_mgf` serializes spectra to MGF. A round-trip test checks exact
  preservation of parsed metadata and finite peak values.
- A synthetic mzML example and native benchmarks for cosine similarity,
  brute-force search, and indexed search.

### Changed

- Decimal parsing now rounds to the nearest representable float to preserve
  exact values across MGF round trips.

## [0.3.0] - 2026-12-27

### Added

- `neutral_loss_spectrum` derives positive precursor-minus-fragment m/z
  differences, and `neutral_loss_cosine_similarity` matches peaks in loss space.
- `cluster_spectra` greedily groups spectra by a cosine threshold and returns
  each representative and its members' original input indices.
- `spectrum_to_json` and `search_results_to_json` export compact JSON strings
  with escaped titles and `null` for non-finite numbers.
- Hand-verifiable tests and README examples for the new APIs.

## [0.2.0] - 2026-12-27

### Added

- MSP (NIST / MassBank) parsing via `parse_msp`: `Name`,
  `PrecursorMZ`, `Charge`, `Num Peaks` headers (case-insensitive),
  `;`-separated peak pairs on one line, peak annotations, and
  declared-peak-count validation. Example file `examples/library.msp`.
- Peak merging and denoising: `merge_peaks` (tolerance clustering
  with intensity-weighted mean m/z), `remove_precursor_peak`, and
  `filter_mz_range`.
- Inverted-index library search: `build_index` and
  `SpectralIndex::search` score only spectra sharing a fragment m/z
  bin with the query; scores match brute-force `search_library`.
- CLI: `--help`, `entropy` (spectral entropy per spectrum), and
  `batch` (search every query in a file) subcommands. Input format
  (MGF or MSP) is chosen by file extension, and `search`/`batch`
  run on the inverted index.
- Edge-case tests: empty and single-peak spectra, zero intensities,
  tolerance boundary, one-to-one peak matching, empty library,
  `top_k` bounds, disabled precursor filtering, CRLF input.

### Changed

- README documents the new features, algorithm citations, and
  performance characteristics; finished roadmap items removed.

## [0.1.0] - 2026-12-27

### Added

- Initial release: MGF parsing, preprocessing (relative-intensity
  filtering, Top-N, sqrt transform, L2 normalization), cosine /
  modified cosine / spectral entropy similarity, precursor-filtered
  Top-K library search, CLI demo (`compare` / `search`), unit tests,
  and README.
