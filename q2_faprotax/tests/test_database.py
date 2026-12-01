import pytest

from q2_faprotax._database import (DatabaseError, assign_labels,
                                   load_database, match_words,
                                   parse_database)

TOY = """# toy database
# Version: 0.1

nitrification\telements:N; aerobic:yes
*Nitrosomonas*                # comment
"*Nitrospira*"
*Proteobacteria*Nitrobacter*

ammonia_oxidizers
*Nitrosomonas*
*Nitrosospira*

nitrite_only
add_group:nitrification
subtract_group:ammonia_oxidizers

aob_in_nitrification
add_group:ammonia_oxidizers
intersect_group:nitrification
"""


def test_match_words_complete_words_in_order():
    assert match_words('*nitrosomonas*', 'd__bacteria; g__nitrosomonas')
    assert match_words('*proteobacteria*nitrobacter*',
                       'p__proteobacteria;c__alpha;g__nitrobacter')
    # order matters
    assert not match_words('*nitrobacter*proteobacteria*',
                           'p__proteobacteria;g__nitrobacter')
    # part of a longer word does not match
    assert not match_words('*bacteria*', 'p__proteobacteria')
    assert not match_words('*nitrosomonas*', 'g__nitrosomonasx')
    # underscore and space separate words, "-" does not
    assert match_words('*escherichia*coli*', 's__escherichia_coli')
    assert not match_words('*burkholderia*',
                           'g__burkholderia-caballeronia-paraburkholderia')
    assert match_words('*es-1*', 'g__es-1')


def test_match_words_reproduces_official_skip():
    # collapse_table.py jumps past a non-word occurrence by its length,
    # so the valid occurrence starting inside it is not seen.
    assert not match_words('*a a*', 'xa a a')
    assert match_words('*a a*', 'y a a')


def test_parse_toy_database():
    db = parse_database(TOY)
    assert db.groups == ['nitrification', 'ammonia_oxidizers',
                         'nitrite_only', 'aob_in_nitrification']
    assert db.version == '0.1'
    assert db.metadata['nitrification'] == {'elements': 'N', 'aerobic': 'yes'}
    assert db.steps['nitrification'] == [
        ('member', '*Nitrosomonas*'), ('member', '*Nitrospira*'),
        ('member', '*Proteobacteria*Nitrobacter*')]
    assert db.steps['nitrite_only'] == [('add', 'nitrification'),
                                        ('subtract', 'ammonia_oxidizers')]


def test_set_operations():
    db = parse_database(TOY)
    labels = ['g__Nitrosomonas', 'g__Nitrospira',
              'p__Proteobacteria; g__Nitrobacter', 'g__Nitrosospira',
              'g__Escherichia', '']
    asg, used = assign_labels(db, labels)
    assert asg['nitrification'] == {0, 1, 2}
    assert asg['ammonia_oxidizers'] == {0, 3}
    assert asg['nitrite_only'] == {1, 2}
    assert asg['aob_in_nitrification'] == {0}
    assert used['nitrification'] == ['*Nitrosomonas*', '*Nitrospira*',
                                     '*Proteobacteria*Nitrobacter*']


def test_identical_labels_and_case():
    db = parse_database(TOY)
    asg, _ = assign_labels(db, ['G__NITROSOMONAS', ' g__nitrosomonas ',
                                'g__Nitrosomonas'])
    assert asg['ammonia_oxidizers'] == {0, 1, 2}


@pytest.mark.parametrize('text,msg', [
    ('a\n*X*\n\na\n*Y*\n', 'more than once'),
    ('a\nadd_group:b\n', 'not defined before'),
    ('a\n*X*\nadd_group:a\n', 'refers to itself'),
    ('# only comments\n', 'No functional groups'),
])
def test_parse_errors(text, msg):
    with pytest.raises(DatabaseError, match=msg):
        parse_database(text)


def test_bundled_database():
    db = load_database()
    assert db.version == '1.2.12'
    assert len(db.groups) == 92
    # unmodified copy of the official release
    assert db.sha256 == ('e5b9eead9f936316410c1a3d58aaa5fe'
                         '4c2fafb8e859d250796ac70486c12963')
    for g in ('methanogenesis', 'nitrification', 'sulfate_respiration',
              'fermentation', 'aerobic_ammonia_oxidation'):
        assert g in db.groups


def test_bundled_database_known_taxa():
    db = load_database()
    labels = [
        'd__Bacteria; p__Proteobacteria; c__Gammaproteobacteria; '
        'o__Burkholderiales; f__Nitrosomonadaceae; g__Nitrosomonas',
        'd__Archaea; p__Euryarchaeota; c__Methanomicrobia; '
        'o__Methanosarcinales; f__Methanosaetaceae; g__Methanosaeta',
        'd__Bacteria; p__Desulfobacterota; c__Desulfovibrionia; '
        'o__Desulfovibrionales; f__Desulfovibrionaceae; g__Desulfovibrio',
    ]
    asg, _ = assign_labels(db, labels)
    assert 0 in asg['aerobic_ammonia_oxidation']
    assert 0 in asg['nitrification']
    assert 1 in asg['methanogenesis']
    assert 1 in asg['acetoclastic_methanogenesis']
    assert 2 in asg['sulfate_respiration']
    assert 0 not in asg['methanogenesis']


def test_silva_methanogen_spelling_needs_aliases():
    # SILVA >= 138 writes "Methanosarciniales"; FAPROTAX "Methanosarcinales".
    from q2_faprotax._taxonomy import add_name_aliases
    db = load_database()
    lab = ('d__Archaea; p__Halobacterota; c__Methanosarcinia; '
           'o__Methanosarciniales; f__Methanosaetaceae; g__Methanosaeta')
    asg, _ = assign_labels(db, [lab])
    assert 0 not in asg['methanogenesis']
    asg, _ = assign_labels(db, [add_name_aliases(lab)])
    assert 0 in asg['methanogenesis']
    assert 0 in asg['acetoclastic_methanogenesis']
