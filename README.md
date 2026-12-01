# `q2-faprotax`

**Functional profiles of prokaryotic taxa with FAPROTAX — a QIIME 2 plugin**

[![CI](https://github.com/LaBiOmicS/q2-faprotax/actions/workflows/ci.yml/badge.svg)](https://github.com/LaBiOmicS/q2-faprotax/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://github.com/LaBiOmicS/q2-faprotax/blob/main/LICENSE)
[![QIIME 2](https://img.shields.io/badge/QIIME%202-2024.10%20%7C%202026.10-purple.svg)](https://qiime2.org)
[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB.svg)](https://www.python.org)
[![FAPROTAX](https://img.shields.io/badge/FAPROTAX-1.2.12-0e7c6f.svg)](http://www.loucalab.com/archive/FAPROTAX)

**Website:** <https://labiomics.github.io/q2-faprotax/>

`q2-faprotax` turns a feature table and its taxonomy into **FAPROTAX**
functional-group profiles (Louca, Parfrey & Doebeli 2016): methanogenesis,
nitrification, sulfate respiration, fermentation and 88 other groups. For
every sample it reports:

* the **reads in each functional group**, and the same as a **fraction of all
  reads of the sample**, as the official FAPROTAX `collapse_table.py` does;
* the **fraction of reads annotated** at all, so that a low value is read as
  "unknown", not as "absent";
* the **features behind each function** and the database entries that
  matched them.

It is a Python implementation of `collapse_table.py` (no R), checked against
the official code, with **FAPROTAX 1.2.12 bundled unmodified**.

Developed by **LaBiOmicS** — Laboratory of Bioinformatics and Omics Sciences, University of Mogi das Cruzes.

## What the validation shows

### Identical to the official FAPROTAX code

The official `read_groups` and `assign_records_to_groups` functions of
FAPROTAX 1.2.12 were run with their defaults on the distinct taxonomy
strings of four real data sets, and their assignments compared with
q2-faprotax group by group:

| Label set | Labels | Assignments (official / q2-faprotax) | Groups that differ | Time (official / q2-faprotax) |
|---|---|---|---|---|
| Built environment, 16S V4, SILVA 138 (1.01 M ASVs) | 5 337 | 4 422 / 4 422 | 0 of 92 | 22.7 s / 0.3 s |
| Same labels with `--p-name-aliases` | 5 337 | 4 484 / 4 484 | 0 of 92 | 27.2 s / 0.4 s |
| eHOMD 15.23 reference taxonomy (oral) | 781 | 1 491 / 1 491 | 0 of 92 | 3.6 s / 0.1 s |
| Anaerobic digesters, 16S V4, SILVA 138 | 1 628 | 1 133 / 1 133 | 0 of 92 | 3.3 s / 0.1 s |

On the full built-environment table (1 013 972 features × 5 765 samples),
`predict-functions` takes about 7 s.

### Taxonomy names matter: methanogens in anaerobic digesters

311 samples from three public Qiita studies of anaerobic digesters (10560,
11161, 11227; 16S V4, Deblur 150 nt), classified against SILVA 138:

| | Default | `--p-name-aliases` |
|---|---|---|
| Reads annotated with any function (median per sample, by study) | 7.8 / 19.2 / 10.8 % | 7.9 / 19.2 / 10.8 % |
| Archaea annotated as *methanogenesis* (% of all reads; archaea = 1.82 %) | 1.53 % | 1.67 % |
| *acetoclastic_methanogenesis*, study 10560 (mean % of reads) | 0.00 % | 0.24 % |

SILVA 138 writes the order of *Methanosaeta* and *Methanosarcina* as
*Methanosarciniales*; FAPROTAX entries say *Methanosarcinales*. With the
default settings, FAPROTAX itself (and therefore q2-faprotax) does not
annotate these acetoclastic methanogens. `--p-name-aliases` recovers every
*Methanosaeta* feature. The archaea left unannotated (*Methanofastidiosales*,
*Bathyarchaeia*) are not in FAPROTAX 1.2.12.

### Test suite

`pytest` runs 25 tests (in CI on the official QIIME 2 2024.10 amplicon and
2026.10 distributions).
They check numbers, not only output types:

* word matching, including an unintuitive detail of the official algorithm,
  and every group set operation (`add_group`, `subtract_group`,
  `intersect_group`);
* that the bundled database is the unmodified FAPROTAX 1.2.12 (checksum) and
  that *Nitrosomonas*, *Methanosaeta* and *Desulfovibrio* land in the
  expected groups;
* read sums per group and relative values against hand-computed tables;
  `min_confidence`; name aliases (including the SILVA methanogen case);
* input errors (features without taxonomy, empty samples, nothing
  annotated, invalid custom databases);
* the visualizer outputs, the group comparison, offline HTML, and every
  usage example through the QIIME 2 Artifact API.

## 1. Installation

`q2-faprotax` is tested in CI against **QIIME 2 2026.10** and the
**QIIME 2 amplicon 2024.10** distribution. Since 2026.4 the amplicon
plugins ship in the main QIIME 2 distribution. No R is needed.

```bash
# QIIME 2 2026.10
wget https://raw.githubusercontent.com/qiime2/distributions/refs/heads/dev/2026.10/qiime2/released/rachis-qiime2-linux-64-conda.yml
conda env create -n qiime2-2026.10 --file rachis-qiime2-linux-64-conda.yml
conda activate qiime2-2026.10
pip install --no-deps git+https://github.com/LaBiOmicS/q2-faprotax.git
qiime dev refresh-cache
qiime faprotax --help
```

For QIIME 2 amplicon 2024.10, use
`https://data.qiime2.org/distro/amplicon/qiime2-amplicon-2024.10-py310-linux-conda.yml`
as the environment file. Every runtime dependency of the plugin is part of
both distributions, hence `--no-deps`. Ready-made environment files that
include the plugin are in [environment-files/](https://github.com/LaBiOmicS/q2-faprotax/tree/main/environment-files/).

For development:

```bash
git clone https://github.com/LaBiOmicS/q2-faprotax.git
cd q2-faprotax
conda env update -n qiime2-2026.10 --file environment.yml   # pytest, pytest-cov, flake8
pip install -e . --no-deps
pytest && flake8
```

See also [`CONTRIBUTING.md`](https://github.com/LaBiOmicS/q2-faprotax/blob/main/CONTRIBUTING.md).

## 2. What it computes

FAPROTAX is a list of functional groups. Each group is defined by taxa
(`*Nitrosomonas*`, `*Methanosarcinales*`, `*Proteobacteria*Nitrobacter*`) and by
set operations on other groups. A feature belongs to a group when its
taxonomy string contains the words of one of the group's entries, in that
order, as complete words (case-insensitive).

For each group and sample:

* **functional table**: sum of the reads of the features in the group
  (`FeatureTable[Frequency]`, FAPROTAX default output);
* **relative functional table**: the same divided by **all** reads of the
  sample, including unannotated features (`FeatureTable[RelativeFrequency]`,
  FAPROTAX `columns_before_collapsing`).

Groups overlap and are nested (*nitrification* contains
*aerobic_ammonia_oxidation*), so a read can count in several groups and
**the columns do not sum to the sample depth or to 1**.

### Taxonomy names

Many FAPROTAX entries also name a phylum, class or order, with names in use
before 2021. `--p-name-aliases` follows the current names in the taxonomy with
the FAPROTAX ones (Bacteroidota → Bacteroidetes, Desulfobacterota →
Deltaproteobacteria, Burkholderiales → Betaproteobacteria,
Methanosarciniales → Methanosarcinales, ...; full list in
`q2_faprotax/_taxonomy.py`), keeping the original name. It is off by default,
so the default output is identical to the official tool. Recommended for
SILVA ≥ 138 and GTDB taxonomies.

## 3. Usage

### 3.1 `predict-functions`

```bash
qiime faprotax predict-functions \
  --i-table table.qza \
  --i-taxonomy taxonomy.qza \
  --p-name-aliases \
  --o-functional-table faprotax-counts.qza \
  --o-relative-functional-table faprotax-relative.qza
```

* `--p-min-confidence 0.7`: features classified with lower confidence are not
  annotated (their reads still count in the sample total).
* `--i-database`: another FAPROTAX release, imported with
  `qiime tools import --type FAPROTAXDatabase --input-path FAPROTAX.txt
  --output-path faprotax-db.qza`. The file is validated on import. If you
  modify the database, the FAPROTAX license requires that you say so.

### 3.2 `summarize`

```bash
qiime faprotax summarize \
  --i-table table.qza \
  --i-taxonomy taxonomy.qza \
  --p-name-aliases \
  --m-metadata-file sample-metadata.tsv \
  --m-metadata-column reactor \
  --o-visualization faprotax.qzv
```

`summarize` takes the taxonomic table, not the functional one, because it
needs the taxonomy to report coverage and which features make up each
function. The report works offline and contains TSVs of every table. With a
metadata column, functions are compared across its groups (groups with at
least 3 samples) by Kruskal–Wallis tests on the relative values, with
Benjamini–Hochberg q-values and ε² effect sizes. The test assumes
independent samples.

### 3.3 Using the functional table downstream

The functional table holds reads in overlapping, nested groups, inferred
from taxonomy. Differential-abundance tests on single functions are
reasonable if you keep that in mind. Diversity indices (e.g. Shannon) over
FAPROTAX groups have no clear meaning, because nested groups count the same
reads several times.

## 4. Semantic types

| Type | Content |
|---|---|
| `FAPROTAXDatabase` | A FAPROTAX database file (`FAPROTAX.txt` format), checked on import |

## 5. Limitations

* Annotations depend only on taxonomy strings. A taxon is assigned a function
  when all its cultured members are known to perform it (Louca et al. 2016).
* The fraction of reads annotated varies between environments and
  taxonomies; check it before comparing functions between studies.

## 6. Documentation

* [`CHANGELOG.md`](https://github.com/LaBiOmicS/q2-faprotax/blob/main/CHANGELOG.md)
* [`CONTRIBUTING.md`](https://github.com/LaBiOmicS/q2-faprotax/blob/main/CONTRIBUTING.md)

## 7. Citations

Run `qiime faprotax --citations` for BibTeX. Report the q2-faprotax version
and whether `--p-name-aliases` was used. The key references are:

1. Louca S, Parfrey LW, Doebeli M (2016). Decoupling function and taxonomy
   in the global ocean microbiome. *Science* 353:1272–1277.
   doi:10.1126/science.aaf4507
2. Bolyen E et al. (2019). Reproducible, interactive, scalable and
   extensible microbiome data science using QIIME 2. *Nature
   Biotechnology* 37:852–857. doi:10.1038/s41587-019-0209-9

To cite the plugin itself, see [CITATION.cff](https://github.com/LaBiOmicS/q2-faprotax/blob/main/CITATION.cff).

## 8. License

Plugin code: MIT
([`LICENSE`](https://github.com/LaBiOmicS/q2-faprotax/blob/main/LICENSE)).
Developed at LaBiOmicS — Laboratory of Bioinformatics and Omics Sciences,
University of Mogi das Cruzes.
FAPROTAX database: © Stilianos Louca, under its own license, reproduced in
the header of `q2_faprotax/data/FAPROTAX.txt`.
