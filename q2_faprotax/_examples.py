"""Usage examples (qiime2.plugin.usage), built in memory and run by the
test suite."""

import biom
import numpy as np
import pandas as pd
import qiime2

TAXA = {
    'F1': 'd__Bacteria; p__Proteobacteria; c__Gammaproteobacteria; '
          'o__Burkholderiales; f__Nitrosomonadaceae; g__Nitrosomonas',
    'F2': 'd__Bacteria; p__Nitrospirota; c__Nitrospiria; o__Nitrospirales; '
          'f__Nitrospiraceae; g__Nitrospira',
    'F3': 'd__Archaea; p__Euryarchaeota; c__Methanomicrobia; '
          'o__Methanosarcinales; f__Methanosaetaceae; g__Methanosaeta',
    'F4': 'd__Bacteria; p__Desulfobacterota; c__Desulfovibrionia; '
          'o__Desulfovibrionales; f__Desulfovibrionaceae; g__Desulfovibrio',
    'F5': 'd__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; '
          'f__Clostridiaceae; g__Clostridium',
    'F6': 'd__Bacteria; p__Proteobacteria; c__Gammaproteobacteria; '
          'o__Enterobacterales; f__Enterobacteriaceae; g__Escherichia',
    'F7': 'Unassigned',
}
COUNTS = np.array([
    [120, 80, 10, 5, 100, 60],
    [60, 40, 5, 2, 50, 30],
    [5, 10, 300, 250, 280, 12],
    [10, 15, 150, 180, 12, 9],
    [40, 60, 200, 160, 50, 45],
    [30, 20, 15, 20, 25, 35],
    [100, 90, 80, 70, 95, 85],
])
SAMPLES = ['S1', 'S2', 'S3', 'S4', 'S5', 'S6']


def _table_factory():
    return qiime2.Artifact.import_data(
        'FeatureTable[Frequency]', biom.Table(COUNTS, list(TAXA), SAMPLES))


def _taxonomy_factory():
    df = pd.DataFrame({'Taxon': list(TAXA.values()),
                       'Confidence': ['0.99'] * len(TAXA)},
                      index=pd.Index(list(TAXA), name='Feature ID'))
    return qiime2.Artifact.import_data('FeatureData[Taxonomy]', df)


def _metadata_factory():
    df = pd.DataFrame({'reactor': ['aerobic', 'aerobic', 'anaerobic',
                                   'anaerobic', 'anaerobic', 'aerobic']},
                      index=pd.Index(SAMPLES, name='sample-id'))
    return qiime2.Metadata(df)


def predict_functions_basic(use):
    table = use.init_artifact('feature_table', _table_factory)
    taxonomy = use.init_artifact('taxonomy', _taxonomy_factory)
    counts, relative = use.action(
        use.UsageAction('faprotax', 'predict_functions'),
        use.UsageInputs(table=table, taxonomy=taxonomy),
        use.UsageOutputNames(functional_table='functional_table',
                             relative_functional_table='relative_table'))
    counts.assert_output_type('FeatureTable[Frequency]')
    relative.assert_output_type('FeatureTable[RelativeFrequency]')


def summarize_by_group(use):
    table = use.init_artifact('feature_table', _table_factory)
    taxonomy = use.init_artifact('taxonomy', _taxonomy_factory)
    md = use.init_metadata('metadata', _metadata_factory)
    column = use.get_metadata_column('reactor', 'reactor', md)
    viz, = use.action(
        use.UsageAction('faprotax', 'summarize'),
        use.UsageInputs(table=table, taxonomy=taxonomy, metadata=column),
        use.UsageOutputNames(visualization='faprotax_summary'))
    viz.assert_output_type('Visualization')
