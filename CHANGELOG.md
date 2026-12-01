# Changelog

All notable changes to `q2-faprotax` are documented in this file. The
project follows the QIIME 2 calendar versioning (`YYYY.MM.patch`).

## [Unreleased]

## [2026.12.1] — 2026-12-01

First public release. Tested with QIIME 2 2026.10 and QIIME 2 amplicon
2024.10.

### Actions
- `predict-functions`: functional tables from a taxonomy and a feature
  table, with a native Python implementation of FAPROTAX
  `collapse_table.py` (database parsing, group set operations, word
  matching). Relative values are fractions of all reads of the sample, as
  in FAPROTAX (`FeatureTable[RelativeFrequency]`).
- `summarize`: fraction of reads annotated per sample, group comparison
  (Kruskal–Wallis, Benjamini–Hochberg q-values, ε²) and TSVs with the
  features behind each function. Works offline.

### Reference data and options
- Bundled FAPROTAX 1.2.12, unmodified; version and checksum in the report.
- `--i-database` (`FAPROTAXDatabase` type) for other FAPROTAX releases.
- `--p-name-aliases` for SILVA ≥ 138 and GTDB names (off by default).
- `--p-min-confidence`.
- Usage examples run by the test suite.

### Distribution
- Installed from GitHub (`pip install --no-deps git+...`) or with the files
  in `environment-files/` (QIIME 2 Library format); `recipe/` builds a
  conda package from the release tag.
- CI: flake8 plus the test suite in the QIIME 2 2024.10 and 2026.10
  distributions, with coverage and a wheel-contents check.
