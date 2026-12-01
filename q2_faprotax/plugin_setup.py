from qiime2.plugin import (Plugin, Citations, Float, Range, Bool, Int,
                           MetadataColumn, Categorical)
from q2_types.feature_table import FeatureTable, Frequency, RelativeFrequency
from q2_types.feature_data import FeatureData, Taxonomy

import q2_faprotax
from q2_faprotax._format import (FAPROTAXDatabase, FAPROTAXDatabaseFormat,
                                 FAPROTAXDatabaseDirectoryFormat)
from q2_faprotax._methods import predict_functions
from q2_faprotax._visualizers import summarize
from q2_faprotax import _examples as ex

citations = Citations.load('citations.bib', package='q2_faprotax')

plugin = Plugin(
    name='faprotax',
    version=q2_faprotax.__version__,
    website='https://labiomics.github.io/q2-faprotax/',
    package='q2_faprotax',
    user_support_text='https://github.com/LaBiOmicS/q2-faprotax/issues',
    citations=[citations['louca2016']],
    description=('Functional annotation of prokaryotic taxa with FAPROTAX '
                 '(Louca et al. 2016). Converts a feature table and its '
                 'taxonomy into functional-group profiles with the same '
                 'rules as the official collapse_table.py, using the '
                 'bundled FAPROTAX 1.2.12 database or a user-supplied one.'),
    short_description='Functional profiles of prokaryotic taxa (FAPROTAX).',
)

plugin.register_formats(FAPROTAXDatabaseFormat,
                        FAPROTAXDatabaseDirectoryFormat)
plugin.register_semantic_types(FAPROTAXDatabase)
plugin.register_semantic_type_to_format(
    FAPROTAXDatabase, artifact_format=FAPROTAXDatabaseDirectoryFormat)

_inputs = {'table': FeatureTable[Frequency],
           'taxonomy': FeatureData[Taxonomy],
           'database': FAPROTAXDatabase}
_input_desc = {
    'table': ('Feature table of read counts. Every feature must have a '
              'taxonomy.'),
    'taxonomy': ('Taxonomic classification of the features. FAPROTAX '
                 'matches the full taxonomy string, so genus and species '
                 'names are needed for most annotations.'),
    'database': ('Optional FAPROTAX database (import FAPROTAX.txt as '
                 'FAPROTAXDatabase). Default: the bundled FAPROTAX 1.2.12, '
                 'unmodified.'),
}
_params = {'min_confidence': Float % Range(0, 1, inclusive_end=True),
           'name_aliases': Bool}
_param_desc = {
    'min_confidence': ('Features whose taxonomy Confidence (or Consensus) '
                       'is below this value are not assigned to any '
                       'function. Their reads still count in the sample '
                       'total. 0 (default) disables the filter, as in '
                       'FAPROTAX.'),
    'name_aliases': ('Follow current phylum and class names in the taxonomy '
                     '(e.g. Bacteroidota, Desulfobacterota, Nitrososphaeria, '
                     'order Burkholderiales) with the names FAPROTAX '
                     'patterns use (Bacteroidetes, Deltaproteobacteria, '
                     'Thaumarchaeota, Betaproteobacteria). Off by default, '
                     'which gives the same result as the official '
                     'collapse_table.py.'),
}

plugin.methods.register_function(
    function=predict_functions,
    inputs=_inputs,
    parameters=_params,
    outputs=[('functional_table', FeatureTable[Frequency]),
             ('relative_functional_table', FeatureTable[RelativeFrequency])],
    input_descriptions=_input_desc,
    parameter_descriptions=_param_desc,
    output_descriptions={
        'functional_table': (
            'Reads per function and sample: the sum of the reads of the '
            'features assigned to each function (FAPROTAX default). Groups '
            'overlap, so a read can count in several functions; only '
            'functions with reads are included.'),
        'relative_functional_table': (
            'The same table divided by the total reads of each sample, '
            'including unassigned features (FAPROTAX '
            '"columns_before_collapsing"). Columns do not sum to 1.'),
    },
    name='Predict functional profiles with FAPROTAX',
    description=('Assigns each feature to the FAPROTAX functional groups '
                 'whose entries match its taxonomy and sums the reads per '
                 'group and sample.'),
    citations=[citations['louca2016']],
    examples={'predict_functions_basic': ex.predict_functions_basic},
)

plugin.visualizers.register_function(
    function=summarize,
    inputs=_inputs,
    parameters={**_params,
                'metadata': MetadataColumn[Categorical],
                'top_n': Int % Range(1, None)},
    input_descriptions=_input_desc,
    parameter_descriptions={
        **_param_desc,
        'metadata': ('Optional categorical column. Functions are compared '
                     'across its groups (groups with at least 3 samples) '
                     'with Kruskal-Wallis tests and Benjamini-Hochberg '
                     'q-values.'),
        'top_n': 'Number of functions shown in the figures.',
    },
    name='Summarize FAPROTAX functional profiles',
    description=('Reports how many features and reads were annotated, the '
                 'percentage of reads per function, the features behind '
                 'each function and, optionally, differences between '
                 'groups of samples.'),
    citations=[citations['louca2016']],
    examples={'summarize_by_group': ex.summarize_by_group},
)

import q2_faprotax._transformer  # noqa: E402,F401  (registers transformers)
