"""QIIME 2 methods."""

import biom
import numpy as np
import pandas as pd

from ._database import Database
from ._engine import annotate


def _to_biom(df):
    data = df.values
    if np.allclose(data, np.round(data)):
        data = np.round(data)
    return biom.Table(data, observation_ids=list(df.index),
                      sample_ids=list(df.columns))


def predict_functions(table: biom.Table,
                      taxonomy: pd.DataFrame,
                      database: Database = None,
                      min_confidence: float = 0.0,
                      name_aliases: bool = False
                      ) -> (biom.Table, biom.Table):
    res = annotate(table, taxonomy, database=database,
                   min_confidence=min_confidence, name_aliases=name_aliases)
    if res.counts.empty:
        raise ValueError(
            'No feature of the table was assigned to a FAPROTAX group. Check '
            'that the taxonomy contains genus or species names (not only '
            'feature IDs or "Unassigned"). With SILVA >= 138 or GTDB '
            'taxonomies, --p-name-aliases can help.')
    return _to_biom(res.counts), _to_biom(res.relative)
