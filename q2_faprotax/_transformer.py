from .plugin_setup import plugin
from ._database import Database, parse_database
from ._format import FAPROTAXDatabaseFormat


@plugin.register_transformer
def _1(ff: FAPROTAXDatabaseFormat) -> Database:
    with ff.open() as fh:
        return parse_database(fh.read(), path=str(ff))
