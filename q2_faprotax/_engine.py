"""Functional profiles from a feature table and its taxonomy."""

import numpy as np
import pandas as pd
from scipy import sparse

from ._database import Database, load_database, assign_labels
from ._taxonomy import prepare_labels


class Annotation:
    """Result of annotating a feature table with FAPROTAX.

    Attributes
    ----------
    counts : pd.DataFrame
        groups x samples, sum of the reads of the features assigned to each
        group (FAPROTAX default output). Only groups with reads.
    depth : pd.Series
        Total reads per sample (all features, assigned or not).
    assigned_reads : pd.Series
        Reads per sample in features assigned to at least one group.
    feature_groups : pd.Series
        feature id -> tuple of groups (database order); only features
        assigned to at least one group.
    group_features : pd.Series
        group -> number of features of the table assigned to it (all
        groups of the database, including those with 0).
    labels : pd.Series
        Label actually matched for each feature.
    low_confidence : pd.Series
        Boolean, features cleared by ``min_confidence``.
    database : Database
    used_members : dict
        group -> database members that matched at least one feature.
    """

    @property
    def relative(self):
        """groups x samples, fraction of all reads of the sample."""
        return self.counts.div(self.depth, axis=1)

    @property
    def assigned_fraction(self):
        return self.assigned_reads / self.depth


def _matrix(table):
    """biom.Table -> (csr features x samples, feature ids, sample ids)."""
    X = table.matrix_data.tocsr().astype(float)
    if X.nnz and X.data.min() < 0:
        raise ValueError('The feature table contains negative values.')
    return (X, list(table.ids(axis='observation')),
            list(table.ids(axis='sample')))


def annotate(table, taxonomy, database=None, min_confidence=0.0,
             name_aliases=False):
    """``database``: a Database, a path, or None for the bundled FAPROTAX."""
    if table.is_empty():
        raise ValueError('The feature table is empty.')
    X, feature_ids, sample_ids = _matrix(table)
    depth = np.asarray(X.sum(axis=0)).ravel()
    empty = [s for s, d in zip(sample_ids, depth) if d == 0]
    if empty:
        raise ValueError(
            '%d sample(s) have no reads (e.g. %s). Remove them with '
            '`qiime feature-table filter-samples --p-min-frequency 1`.'
            % (len(empty), ', '.join(map(str, empty[:5]))))

    labels, low = prepare_labels(taxonomy, feature_ids, min_confidence,
                                 name_aliases)
    db = (database if isinstance(database, Database)
          else load_database(database))
    assignments, used = assign_labels(db, labels)

    groups = list(assignments)
    rows, cols = [], []
    for gi, g in enumerate(groups):
        recs = sorted(assignments[g])
        rows.extend([gi] * len(recs))
        cols.extend(recs)
    A = sparse.csr_matrix((np.ones(len(rows)), (rows, cols)),
                          shape=(len(groups), len(feature_ids)))
    counts = np.asarray((A @ X).todense())
    any_group = np.asarray(A.sum(axis=0)).ravel() > 0
    assigned = np.asarray(X[any_group].sum(axis=0)).ravel()

    res = Annotation()
    full = pd.DataFrame(counts, index=groups, columns=sample_ids)
    keep = full.sum(axis=1) > 0
    res.counts = full.loc[keep]
    res.counts.index.name = 'function'
    res.depth = pd.Series(depth, index=sample_ids, name='depth')
    res.assigned_reads = pd.Series(assigned, index=sample_ids,
                                   name='assigned_reads')
    fg = {}
    for g in groups:
        for r in assignments[g]:
            fg.setdefault(r, []).append(g)
    res.feature_groups = pd.Series(
        {feature_ids[r]: tuple(gs) for r, gs in sorted(fg.items())},
        dtype=object)
    res.group_features = pd.Series(
        {g: len(assignments[g]) for g in groups}, name='n_features')
    res.labels = pd.Series(labels, index=feature_ids, name='label')
    res.low_confidence = low
    res.database = db
    res.used_members = used
    res.n_features = len(feature_ids)
    return res
