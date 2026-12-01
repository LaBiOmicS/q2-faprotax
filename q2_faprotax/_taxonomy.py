"""Preparation of taxonomy labels before matching.

FAPROTAX matches the full taxonomy string of each feature. Two optional
transformations are applied here; both are off in the official
collapse_table.py and are reported by the visualizer:

* ``min_confidence``: features classified with lower confidence get an empty
  label and are not assigned to any group.
* ``name_aliases``: the current names of some phyla and classes are followed
  by the name that FAPROTAX patterns use (e.g. "Bacteroidota" by
  "Bacteroidetes"). Many FAPROTAX members are written as
  ``*<phylum or class>*<genus>*`` with the names in use before 2021, so
  taxonomies such as SILVA >= 138 and GTDB miss them. The original name is
  kept, so patterns that already use the new name still match.
"""

import re
import warnings

import pandas as pd

CONFIDENCE_COLUMNS = ('Confidence', 'Consensus')

# new name -> name used by FAPROTAX patterns. Only renamings where the old
# taxon is the same clade (or contains it) are listed.
NAME_ALIASES = {
    # phyla (LPSN 2021, GTDB, SILVA >= 138)
    'Pseudomonadota': 'Proteobacteria',
    'Bacillota': 'Firmicutes',
    'Actinomycetota': 'Actinobacteria',
    'Actinobacteriota': 'Actinobacteria',
    'Bacteroidota': 'Bacteroidetes',
    'Chloroflexota': 'Chloroflexi',
    'Cyanobacteriota': 'Cyanobacteria',
    'Planctomycetota': 'Planctomycetes',
    'Verrucomicrobiota': 'Verrucomicrobia',
    'Acidobacteriota': 'Acidobacteria',
    'Nitrospirota': 'Nitrospirae',
    'Spirochaetota': 'Spirochaetes',
    'Fusobacteriota': 'Fusobacteria',
    'Mycoplasmatota': 'Tenericutes',
    'Chlorobiota': 'Chlorobi',
    'Deinococcota': 'Deinococcus-Thermus',
    'Thermodesulfobacteriota': 'Deltaproteobacteria',
    # former classes of Proteobacteria raised to phyla
    'Desulfobacterota': 'Deltaproteobacteria',
    'Myxococcota': 'Deltaproteobacteria',
    'Bdellovibrionota': 'Deltaproteobacteria',
    'Campylobacterota': 'Epsilonproteobacteria',
    # Betaproteobacteria is the order Burkholderiales of Gammaproteobacteria
    # in SILVA >= 138 and GTDB
    'Burkholderiales': 'Betaproteobacteria',
    # archaea
    # SILVA >= 138 spells the order "Methanosarciniales"; GTDB splits
    # Methanothrix (= Methanosaeta) into its own order and family.
    'Methanosarciniales': 'Methanosarcinales',
    'Methanotrichales': 'Methanosarcinales',
    'Methanotrichaceae': 'Methanosaetaceae',
    'Methanothrix': 'Methanosaeta',
    'Thermoproteota': 'Crenarchaeota',
    'Nitrososphaeria': 'Thaumarchaeota',
    'Nitrososphaerota': 'Thaumarchaeota',
    'Halobacteriota': 'Euryarchaeota',
    'Halobacterota': 'Euryarchaeota',
    'Methanobacteriota': 'Euryarchaeota',
    'Thermoplasmatota': 'Euryarchaeota',
}

_ALIAS_RE = re.compile(
    r'(?<![^\W_])(?<!-)(%s)(?![^\W_])(?!-)'
    % '|'.join(sorted(map(re.escape, NAME_ALIASES), key=len, reverse=True)),
    re.IGNORECASE)
_ALIAS_LOWER = {k.lower(): v for k, v in NAME_ALIASES.items()}


def add_name_aliases(label):
    """Insert the FAPROTAX name after each renamed taxon in ``label``."""
    if not label:
        return label
    return _ALIAS_RE.sub(
        lambda m: '%s %s' % (m.group(1), _ALIAS_LOWER[m.group(1).lower()]),
        label)


def confidence_series(taxonomy):
    """Numeric confidence per feature, or None if there is no such column."""
    for col in CONFIDENCE_COLUMNS:
        if col in taxonomy.columns:
            return pd.to_numeric(taxonomy[col], errors='coerce')
    return None


def prepare_labels(taxonomy, feature_ids, min_confidence=0.0,
                   name_aliases=False):
    """Taxonomy labels for ``feature_ids`` (in that order).

    Returns ``(labels, low_confidence)`` where ``low_confidence`` is a boolean
    Series (index = feature id) of features whose label was cleared.
    """
    if 'Taxon' not in taxonomy.columns:
        raise ValueError('The taxonomy has no "Taxon" column.')
    taxa = taxonomy['Taxon']
    if taxa.index.has_duplicates:
        dup = taxa.index[taxa.index.duplicated()].unique()
        raise ValueError('The taxonomy contains duplicated feature IDs '
                         '(e.g. %s).' % ', '.join(map(str, dup[:5])))
    missing = [f for f in feature_ids if f not in taxa.index]
    if missing:
        raise ValueError(
            '%d feature(s) of the table have no taxonomy (e.g. %s). Use a '
            'taxonomy produced from the same representative sequences, or '
            'filter the table with `qiime feature-table filter-features`.'
            % (len(missing), ', '.join(map(str, missing[:5]))))
    labels = taxa.reindex(feature_ids).fillna('').astype(str).str.strip()

    low = pd.Series(False, index=labels.index)
    if min_confidence > 0:
        conf = confidence_series(taxonomy)
        if conf is None or conf.reindex(feature_ids).isna().all():
            warnings.warn(
                'min_confidence was set but the taxonomy has no numeric '
                'Confidence column; no feature was filtered.', UserWarning)
        else:
            conf = conf.reindex(feature_ids)
            low = (conf < min_confidence).fillna(False)
            labels[low.values] = ''
    if name_aliases:
        labels = labels.map(add_name_aliases)
    return list(labels), low
