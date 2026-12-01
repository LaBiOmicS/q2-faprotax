import os
import tempfile

import biom
import numpy as np
import pandas as pd
import pytest
import qiime2
from qiime2.plugin.testing import TestPluginBase

from q2_faprotax._database import parse_database
from q2_faprotax._engine import annotate
from q2_faprotax._methods import predict_functions
from q2_faprotax._taxonomy import add_name_aliases
from q2_faprotax._visualizers import bh, summarize
from q2_faprotax import _examples as ex

TOY = """
ammonia_oxidation
*Nitrosomonas*

nitrite_oxidation
*Nitrospira*

nitrification
add_group:ammonia_oxidation
add_group:nitrite_oxidation

dyadobacter_group
*Bacteroidetes*Dyadobacter*
"""


@pytest.fixture
def toy():
    counts = np.array([[10, 0, 5],    # F1 Nitrosomonas
                       [20, 30, 5],   # F2 Nitrospira
                       [70, 70, 0],   # F3 unassigned
                       [0, 0, 10]])   # F4 Dyadobacter (new phylum name)
    table = biom.Table(counts, ['F1', 'F2', 'F3', 'F4'], ['a', 'b', 'c'])
    tax = pd.DataFrame({
        'Taxon': ['d__Bacteria; g__Nitrosomonas', 'd__Bacteria; g__Nitrospira',
                  'd__Bacteria; g__Escherichia',
                  'd__Bacteria; p__Bacteroidota; g__Dyadobacter'],
        'Confidence': ['0.99', '0.6', '0.99', '0.99']},
        index=pd.Index(['F1', 'F2', 'F3', 'F4'], name='Feature ID'))
    return table, tax, parse_database(TOY)


def test_counts_and_relative(toy):
    table, tax, db = toy
    res = annotate(table, tax, database=db)
    c = res.counts
    assert list(c.index) == ['ammonia_oxidation', 'nitrite_oxidation',
                             'nitrification']
    np.testing.assert_array_equal(c.loc['nitrification'], [30, 30, 10])
    np.testing.assert_array_equal(c.loc['ammonia_oxidation'], [10, 0, 5])
    # denominator: all reads of the sample, assigned or not
    np.testing.assert_allclose(res.relative.loc['nitrification'],
                               [0.3, 0.3, 0.5])
    np.testing.assert_allclose(res.assigned_fraction, [0.3, 0.3, 0.5])
    assert res.feature_groups['F1'] == ('ammonia_oxidation', 'nitrification')


def test_min_confidence(toy):
    table, tax, db = toy
    res = annotate(table, tax, database=db, min_confidence=0.7)
    assert 'nitrite_oxidation' not in res.counts.index
    assert res.low_confidence.sum() == 1
    np.testing.assert_array_equal(res.depth, [100, 100, 20])


def test_name_aliases(toy):
    table, tax, db = toy
    assert 'dyadobacter_group' not in annotate(table, tax, db).counts.index
    res = annotate(table, tax, db, name_aliases=True)
    np.testing.assert_array_equal(res.counts.loc['dyadobacter_group'],
                                  [0, 0, 10])
    assert add_name_aliases('p__Bacteroidota_A; g__X') == \
        'p__Bacteroidota Bacteroidetes_A; g__X'
    assert add_name_aliases('p__Pseudomonadota;o__Burkholderiales') == \
        ('p__Pseudomonadota Proteobacteria;'
         'o__Burkholderiales Betaproteobacteria')
    # only whole names
    assert add_name_aliases('g__Bacteroidotax') == 'g__Bacteroidotax'


def test_predict_functions_outputs(toy):
    table, tax, db = toy
    counts, rel = predict_functions(table, tax, database=db)
    assert counts.ids('observation').tolist() == [
        'ammonia_oxidation', 'nitrite_oxidation', 'nitrification']
    assert counts.ids().tolist() == ['a', 'b', 'c']
    np.testing.assert_allclose(rel.data('c'), [0.25, 0.25, 0.5])


def test_errors(toy):
    table, tax, db = toy
    with pytest.raises(ValueError, match='have no taxonomy'):
        predict_functions(table, tax.drop('F3'), database=db)
    empty = biom.Table(np.array([[1, 0], [1, 0]]), ['F1', 'F2'], ['a', 'b'])
    with pytest.raises(ValueError, match='have no reads'):
        predict_functions(empty, tax, database=db)
    none = biom.Table(np.array([[5, 5]]), ['F3'], ['a', 'b'])
    with pytest.raises(ValueError, match='No feature'):
        predict_functions(none, tax, database=db)


def test_bh():
    q = bh([0.01, 0.04, 0.03, np.nan])
    np.testing.assert_allclose(q[:3], [0.03, 0.04, 0.04])
    assert np.isnan(q[3])


def test_summarize_with_groups():
    table = biom.Table(ex.COUNTS, list(ex.TAXA), ex.SAMPLES)
    tax = pd.DataFrame({'Taxon': list(ex.TAXA.values())},
                       index=pd.Index(list(ex.TAXA), name='Feature ID'))
    md = ex._metadata_factory().get_column('reactor')
    with tempfile.TemporaryDirectory() as d:
        summarize(d, table, tax, metadata=md)
        for f in ('index.html', 'functional-counts.tsv',
                  'functional-relative.tsv', 'function-summary.tsv',
                  'sample-coverage.tsv', 'feature-assignments.tsv',
                  'matched-members.tsv', 'group-tests.tsv',
                  'top-functions.png', 'functions-by-group.png',
                  'assigned-fraction.svg'):
            assert os.path.exists(os.path.join(d, f)), f
        t = pd.read_csv(os.path.join(d, 'group-tests.tsv'), sep='\t',
                        index_col=0)
        assert 'methanogenesis' in t.index
        fa = pd.read_csv(os.path.join(d, 'feature-assignments.tsv'),
                         sep='\t', index_col=0)
        assert 'F7' not in fa.index
        html = open(os.path.join(d, 'index.html')).read()
        assert 'np.float64' not in html
        assert 'cdn.' not in html


def test_summarize_missing_metadata():
    table = biom.Table(ex.COUNTS, list(ex.TAXA), ex.SAMPLES)
    tax = pd.DataFrame({'Taxon': list(ex.TAXA.values())},
                       index=pd.Index(list(ex.TAXA), name='Feature ID'))
    md = ex._metadata_factory().filter_ids(ex.SAMPLES[:4]).get_column(
        'reactor')
    with tempfile.TemporaryDirectory() as d:
        with pytest.raises(ValueError, match='missing from the metadata'):
            summarize(d, table, tax, metadata=md)


def test_custom_database_artifact(tmp_path):
    p = tmp_path / 'FAPROTAX.txt'
    p.write_text(TOY)
    art = qiime2.Artifact.import_data('FAPROTAXDatabase', str(p))
    from qiime2.plugins import faprotax
    t = qiime2.Artifact.import_data(
        'FeatureTable[Frequency]',
        biom.Table(ex.COUNTS, list(ex.TAXA), ex.SAMPLES))
    tx = ex._taxonomy_factory()
    res = faprotax.methods.predict_functions(table=t, taxonomy=tx,
                                             database=art)
    ids = res.functional_table.view(biom.Table).ids('observation')
    assert set(ids) <= {'ammonia_oxidation', 'nitrite_oxidation',
                        'nitrification', 'dyadobacter_group'}
    assert str(res.relative_functional_table.type) == \
        'FeatureTable[RelativeFrequency]'


def test_invalid_database_rejected(tmp_path):
    p = tmp_path / 'FAPROTAX.txt'
    p.write_text('a\nadd_group:missing\n')
    with pytest.raises(Exception, match='not defined before'):
        qiime2.Artifact.import_data('FAPROTAXDatabase', str(p))


class TestPluginSetup(TestPluginBase):
    package = 'q2_faprotax.tests'

    def test_actions(self):
        assert set(self.plugin.actions) == {'predict_functions', 'summarize'}

    def test_examples(self):
        self.execute_examples()

    def test_every_action_has_an_example(self):
        for name, action in self.plugin.actions.items():
            self.assertTrue(action.examples, name)
