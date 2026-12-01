"""Semantic type and format for a FAPROTAX-style database file."""

import qiime2.plugin.model as model
from qiime2.plugin import SemanticType

from ._database import DatabaseError, parse_database

# A functional-group database in the FAPROTAX text format. Lets users run
# another FAPROTAX release, or a modified one, instead of the bundled 1.2.12.
FAPROTAXDatabase = SemanticType('FAPROTAXDatabase')


class FAPROTAXDatabaseFormat(model.TextFileFormat):
    """FAPROTAX database text file (format of FAPROTAX.txt)."""

    def _validate_(self, level):
        with self.open() as fh:
            text = fh.read()
        try:
            parse_database(text)
        except DatabaseError as e:
            raise model.ValidationError(str(e))
        except UnicodeDecodeError:
            raise model.ValidationError('The file is not UTF-8 text.')


FAPROTAXDatabaseDirectoryFormat = model.SingleFileDirectoryFormat(
    'FAPROTAXDatabaseDirectoryFormat', 'FAPROTAX.txt',
    FAPROTAXDatabaseFormat)
