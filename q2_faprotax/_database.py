"""FAPROTAX database parsing and taxon-to-group assignment.

This is a port of the parts of ``collapse_table.py`` (FAPROTAX 1.2.12, by
Stilianos Louca) that FAPROTAX uses by default:

* multi-line group definitions, ``#`` comments, optional quotes around
  members, group metadata after the group name;
* group set operations (``add_group:``, ``subtract_group:``,
  ``intersect_group:``), applied in the order written;
* members defined as "words" (``--group_members_defined_as words``, the
  default), matched case-insensitively, with ``-`` as the only extra word
  symbol (``--valid_word_symbols -``).

The matching function ``match_words`` reproduces ``find_matches_to_words_
expression`` exactly, including how it skips past an occurrence that is not a
complete word. Speed comes from an inverted index of label tokens that is used
only to discard labels that cannot match; every remaining label is checked
with ``match_words``.
"""

import hashlib
import os
import re
from collections import OrderedDict

SET_OPERATIONS = ('add_group:', 'subtract_group:', 'intersect_group:')
VALID_WORD_SYMBOLS = '-'
DEFAULT_DATABASE = os.path.join(os.path.dirname(__file__), 'data',
                                'FAPROTAX.txt')

# A token is a maximal run of characters that count as part of a word for
# FAPROTAX: alphanumerics (str.isalnum) and the extra word symbols.
_TOKEN_RE = re.compile(r'(?:[^\W_]|-)+')
_VERSION_RE = re.compile(r'^#\s*Version:\s*(\S+)', re.MULTILINE)


class DatabaseError(ValueError):
    pass


class Database:
    """Parsed FAPROTAX-style database.

    Attributes
    ----------
    groups : list of str
        Group names in file order.
    steps : dict
        group -> list of ``('member', pattern)`` or ``(op, group)`` with op
        in ``add``, ``subtract``, ``intersect``, in file order.
    metadata : dict
        group -> dict of the metadata written after the group name.
    version : str or None
        Value of the ``# Version:`` header line, if any.
    sha256 : str
        Checksum of the file the database was read from.
    """

    def __init__(self, groups, steps, metadata, version, sha256, path):
        self.groups = groups
        self.steps = steps
        self.metadata = metadata
        self.version = version
        self.sha256 = sha256
        self.path = path

    @property
    def n_members(self):
        return sum(1 for g in self.groups for k, _ in self.steps[g]
                   if k == 'member')


def _parse_group_metadata(text):
    meta = OrderedDict()
    if not text:
        return meta
    for entry in text.split(';'):
        parts = entry.split(':', 1)
        key = parts[0].strip()
        if len(parts) == 1:
            meta[key] = ''
        else:
            values = [v.strip() for v in parts[1].split(',')]
            meta[key] = values[0] if len(values) == 1 else values
    return meta


def parse_database(text, path=None):
    """Parse the text of a FAPROTAX database file."""
    groups = []
    steps = {}
    metadata = {}
    current = None
    for lineno, original in enumerate(text.splitlines(), start=1):
        if original.strip() == '':
            current = None
            continue
        line = original.split('#', 1)[0].strip()
        if len(line) > 0 and line[0] in '"\'' and line[-1] in '"\'':
            line = line[1:-1]
        if line == '':
            continue
        if current is None:
            parts = line.split(None, 1)
            name = parts[0]
            if name in steps:
                raise DatabaseError(
                    'Line %d: group "%s" is defined more than once.'
                    % (lineno, name))
            groups.append(name)
            steps[name] = []
            metadata[name] = _parse_group_metadata(
                parts[1] if len(parts) > 1 else '')
            current = name
            continue
        op = next((k for k in SET_OPERATIONS if line.startswith(k)), None)
        if op is not None:
            target = line[len(op):]
            if target == current:
                raise DatabaseError('Line %d: group "%s" refers to itself.'
                                    % (lineno, current))
            if target not in steps:
                raise DatabaseError(
                    'Line %d: group "%s" refers to "%s", which is not '
                    'defined before it.' % (lineno, current, target))
            steps[current].append((op[:-len('_group:')], target))
        else:
            steps[current].append(('member', line))
    if not groups:
        raise DatabaseError('No functional groups were found in the '
                            'database file.')
    if not any(k == 'member' for g in groups for k, _ in steps[g]):
        raise DatabaseError('The database defines groups but no members.')
    m = _VERSION_RE.search(text)
    sha = hashlib.sha256(text.encode('utf-8')).hexdigest()
    return Database(groups, steps, metadata, m.group(1) if m else None, sha,
                    path)


def load_database(path=None):
    """Read a database file (the bundled FAPROTAX by default)."""
    path = DEFAULT_DATABASE if path is None else str(path)
    with open(path, encoding='utf-8') as fh:
        text = fh.read()
    return parse_database(text, path)


def _is_word_char(c):
    return c.isalnum() or c in VALID_WORD_SYMBOLS


def match_words(expression, candidate):
    """True if ``candidate`` matches the words ``expression``.

    Port of ``find_matches_to_words_expression`` from collapse_table.py for a
    single candidate. Both arguments must already be lower case.
    """
    words = [w for w in expression.split('*') if w]
    n = len(candidate)
    next_start = 0
    found = True
    for word in words:
        found = False
        while True:
            pos = candidate.find(word, next_start)
            if pos < 0:
                found = False
                break
            next_start = pos + len(word)
            if pos > 0 and _is_word_char(candidate[pos - 1]):
                continue
            if next_start < n and _is_word_char(candidate[next_start]):
                continue
            found = True
            break
        if not found:
            break
    return found


def _tokens(text):
    return _TOKEN_RE.findall(text)


class _LabelIndex:
    """Inverted index token -> set of label positions."""

    def __init__(self, labels):
        self.labels = labels
        self.index = {}
        for i, lab in enumerate(labels):
            for tok in set(_tokens(lab)):
                self.index.setdefault(tok, set()).add(i)
        self.all = frozenset(range(len(labels)))

    def candidates(self, expression):
        toks = set()
        for word in expression.split('*'):
            toks.update(_tokens(word))
        if not toks:
            return self.all
        sets = []
        for t in toks:
            s = self.index.get(t)
            if not s:
                return frozenset()
            sets.append(s)
        sets.sort(key=len)
        out = set(sets[0])
        for s in sets[1:]:
            out &= s
            if not out:
                break
        return out

    def matches(self, expression):
        return {i for i in self.candidates(expression)
                if match_words(expression, self.labels[i])}


def assign_labels(database, labels):
    """Assign taxonomy labels to the database groups.

    Parameters
    ----------
    database : Database
    labels : sequence of str
        One label per record (e.g. a QIIME 2 taxonomy string per feature).
        Matching is case-insensitive and ignores flanking whitespace, as in
        collapse_table.py. Empty labels match nothing.

    Returns
    -------
    assignments : OrderedDict
        group -> set of record indices, in database order.
    used_members : dict
        group -> list of member patterns that matched at least one record.
    """
    norm = [('' if lab is None else str(lab)).strip().lower()
            for lab in labels]
    # Records with identical labels are matched once.
    unique = list(OrderedDict.fromkeys(norm))
    pos = {lab: k for k, lab in enumerate(unique)}
    record_of = [pos[lab] for lab in norm]
    index = _LabelIndex(unique)

    cache = {}
    group_sets = OrderedDict()
    used = {}
    for g in database.groups:
        cur = set()
        used[g] = []
        for kind, value in database.steps[g]:
            if kind == 'member':
                expr = value.lower()
                hit = cache.get(expr)
                if hit is None:
                    hit = index.matches(expr)
                    cache[expr] = hit
                if hit:
                    used[g].append(value)
                    cur |= hit
            elif kind == 'add':
                cur |= group_sets[value]
            elif kind == 'subtract':
                cur -= group_sets[value]
            else:
                cur &= group_sets[value]
        group_sets[g] = cur

    # Map unique-label indices back to record indices.
    members_of = {}
    for r, u in enumerate(record_of):
        members_of.setdefault(u, []).append(r)
    assignments = OrderedDict()
    for g, s in group_sets.items():
        recs = set()
        for u in s:
            recs.update(members_of[u])
        assignments[g] = recs
    return assignments, used
