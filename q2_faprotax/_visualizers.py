"""QIIME 2 visualizer.

Figures are rendered with matplotlib (PNG + SVG) and shipped inside the .qzv,
so the visualization works offline.
"""

import os

import biom
import matplotlib
import numpy as np
import pandas as pd
import qiime2
import q2templates
from scipy import stats

from ._database import Database
from ._engine import annotate

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

BLUE = '#0072B2'
MIN_GROUP_SIZE = 3
TEMPLATE = os.path.join(os.path.dirname(__file__), 'assets', 'summarize',
                        'index.html')


def _save(fig, output_dir, stem):
    for ext in ('png', 'svg'):
        fig.savefig(os.path.join(output_dir, '%s.%s' % (stem, ext)),
                    dpi=150, bbox_inches='tight')
    plt.close(fig)
    return '%s.png' % stem


def bh(p):
    """Benjamini-Hochberg q-values (NaN kept)."""
    p = np.asarray(p, dtype=float)
    q = np.full(p.shape, np.nan)
    ok = ~np.isnan(p)
    n = ok.sum()
    if n == 0:
        return q
    pv = p[ok]
    order = np.argsort(pv)
    ranked = pv[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(ranked, 1.0)
    q[ok] = out
    return q


def function_summary(res):
    rel = res.relative
    out = pd.DataFrame({
        'n_features': res.group_features.reindex(rel.index),
        'total_reads': res.counts.sum(axis=1),
        'mean_percent': rel.mean(axis=1) * 100,
        'median_percent': rel.median(axis=1) * 100,
        'max_percent': rel.max(axis=1) * 100,
        'prevalence_percent': (rel > 0).mean(axis=1) * 100,
    })
    out.index.name = 'function'
    return out.sort_values('mean_percent', ascending=False)


def group_tests(rel, groups):
    """Kruskal-Wallis per function across metadata groups.

    ``rel``: functions x samples; ``groups``: sample -> group (no NaN).
    Returns (table, means) where means is functions x groups (% of reads).
    """
    labels = sorted(groups.unique(), key=str)
    cols = [groups.index[groups == g] for g in labels]
    means = pd.DataFrame({str(g): rel[c].mean(axis=1) * 100
                          for g, c in zip(labels, cols)})
    n = len(groups)
    k = len(labels)
    rows = []
    for f in rel.index:
        samples = [rel.loc[f, c].values for c in cols]
        allv = np.concatenate(samples)
        if np.ptp(allv) == 0:
            h, p = np.nan, np.nan
        else:
            h, p = stats.kruskal(*samples)
        eps = (h - k + 1) / (n - k) if (np.isfinite(h) and n > k) else np.nan
        rows.append({'function': f, 'H': h, 'epsilon_squared': eps,
                     'p_value': p})
    tab = pd.DataFrame(rows).set_index('function')
    tab['q_value'] = bh(tab['p_value'].values)
    tab = tab.join(means.add_prefix('mean_percent_'))
    return tab.sort_values(['q_value', 'p_value'], na_position='last'), means


def _plot_top(summary, top_n, output_dir):
    top = summary.head(top_n).iloc[::-1]
    fig, ax = plt.subplots(figsize=(7, 0.28 * len(top) + 1.2))
    ax.barh(top.index, top['mean_percent'], color=BLUE)
    ax.set_xlabel('Mean % of sample reads')
    ax.spines[['top', 'right']].set_visible(False)
    return _save(fig, output_dir, 'top-functions')


def _plot_coverage(frac, output_dir):
    fig, ax = plt.subplots(figsize=(6, 3.6))
    ax.hist(frac * 100, bins=min(30, max(5, len(frac) // 2)), range=(0, 100),
            color=BLUE, edgecolor='white')
    ax.set_xlabel('% of reads assigned to at least one function')
    ax.set_ylabel('Samples')
    ax.spines[['top', 'right']].set_visible(False)
    return _save(fig, output_dir, 'assigned-fraction')


def _plot_heatmap(means, order, output_dir):
    m = means.reindex(order)
    fig, ax = plt.subplots(figsize=(max(4, 0.6 * m.shape[1] + 3),
                                    0.28 * m.shape[0] + 1.5))
    im = ax.imshow(m.values, aspect='auto', cmap='viridis')
    ax.set_yticks(range(m.shape[0]))
    ax.set_yticklabels(m.index)
    ax.set_xticks(range(m.shape[1]))
    ax.set_xticklabels(m.columns, rotation=40, ha='right')
    fig.colorbar(im, ax=ax, label='Mean % of sample reads')
    return _save(fig, output_dir, 'functions-by-group')


def _html(df, fmt):
    shown = df.copy()
    for c, f in fmt.items():
        if c in shown:
            shown[c] = shown[c].map(lambda v: '' if pd.isna(v) else f % v)
    return shown.to_html(classes='table table-striped table-hover',
                         border=0, escape=True)


def summarize(output_dir: str,
              table: biom.Table,
              taxonomy: pd.DataFrame,
              database: Database = None,
              metadata: qiime2.CategoricalMetadataColumn = None,
              min_confidence: float = 0.0,
              name_aliases: bool = False,
              top_n: int = 25) -> None:
    res = annotate(table, taxonomy, database=database,
                   min_confidence=min_confidence, name_aliases=name_aliases)
    db = res.database
    notes = []
    if res.counts.empty:
        notes.append('No feature was assigned to any FAPROTAX group.')

    # --- downloads -------------------------------------------------------
    res.counts.to_csv(os.path.join(output_dir, 'functional-counts.tsv'),
                      sep='\t')
    res.relative.to_csv(os.path.join(output_dir, 'functional-relative.tsv'),
                        sep='\t')
    cov = pd.DataFrame({'depth': res.depth,
                        'assigned_reads': res.assigned_reads,
                        'assigned_fraction': res.assigned_fraction})
    cov.index.name = 'sample-id'
    cov.to_csv(os.path.join(output_dir, 'sample-coverage.tsv'), sep='\t')
    fa = pd.DataFrame({
        'taxon': res.labels.reindex(res.feature_groups.index),
        'functions': res.feature_groups.map(lambda g: ','.join(g)),
    })
    fa.index.name = 'feature-id'
    fa.to_csv(os.path.join(output_dir, 'feature-assignments.tsv'), sep='\t')
    members = pd.DataFrame(
        [(g, m) for g in db.groups for m in res.used_members[g]],
        columns=['function', 'matched_member'])
    members.to_csv(os.path.join(output_dir, 'matched-members.tsv'),
                   sep='\t', index=False)

    summary = function_summary(res)
    summary.to_csv(os.path.join(output_dir, 'function-summary.tsv'),
                   sep='\t')
    unrepresented = [g for g in db.groups if g not in res.counts.index]

    figures = {'coverage': _plot_coverage(res.assigned_fraction, output_dir),
               'top': None, 'heatmap': None}
    if not summary.empty:
        figures['top'] = _plot_top(summary, top_n, output_dir)

    # --- metadata groups ---------------------------------------------------
    tests_html = None
    n_groups = 0
    if metadata is not None and not res.counts.empty:
        md = metadata.to_series()
        sids = list(res.depth.index)
        missing = [s for s in sids if s not in md.index]
        if missing:
            raise ValueError(
                '%d sample(s) are missing from the metadata (e.g. %s).'
                % (len(missing), ', '.join(map(str, missing[:5]))))
        groups = md.reindex(sids).dropna()
        if len(groups) < len(sids):
            notes.append('%d sample(s) with no value in column "%s" were '
                         'left out of the group comparison.'
                         % (len(sids) - len(groups), md.name))
        sizes = groups.value_counts()
        small = [str(g) for g, n in sizes.items() if n < MIN_GROUP_SIZE]
        if small:
            notes.append('Groups with fewer than %d samples were left out of '
                         'the comparison: %s.'
                         % (MIN_GROUP_SIZE, ', '.join(small)))
            groups = groups[groups.isin(sizes[sizes >= MIN_GROUP_SIZE].index)]
        n_groups = groups.nunique()
        if n_groups >= 2:
            tests, means = group_tests(res.relative[groups.index], groups)
            tests.to_csv(os.path.join(output_dir, 'group-tests.tsv'),
                         sep='\t')
            means.to_csv(os.path.join(output_dir, 'group-means.tsv'),
                         sep='\t')
            order = list(summary.head(top_n).index)
            figures['heatmap'] = _plot_heatmap(means, order, output_dir)
            fmt = {'H': '%.2f', 'epsilon_squared': '%.3f',
                   'p_value': '%.3g', 'q_value': '%.3g'}
            fmt.update({c: '%.3f' for c in tests.columns
                        if c.startswith('mean_percent_')})
            tests_html = _html(tests, fmt)
        else:
            notes.append('Fewer than 2 groups with at least %d samples: no '
                         'comparison was run.' % MIN_GROUP_SIZE)

    frac = res.assigned_fraction
    context = {
        'title': 'FAPROTAX functional profiles',
        'notes': notes,
        'n_samples': len(res.depth),
        'n_features': res.n_features,
        'n_assigned_features': len(res.feature_groups),
        'pct_assigned_features': 100 * len(res.feature_groups)
        / res.n_features,
        'frac_median': 100 * frac.median(),
        'frac_min': 100 * frac.min(),
        'frac_max': 100 * frac.max(),
        'n_functions': len(res.counts),
        'n_db_groups': len(db.groups),
        'unrepresented': unrepresented,
        'db_version': db.version or 'unknown',
        'db_sha': db.sha256[:12],
        'custom_db': database is not None,
        'min_confidence': min_confidence,
        'n_low_conf': int(res.low_confidence.sum()),
        'name_aliases': name_aliases,
        'summary_table': _html(summary, {
            'total_reads': '%.0f', 'mean_percent': '%.3f',
            'median_percent': '%.3f', 'max_percent': '%.3f',
            'prevalence_percent': '%.1f'}),
        'tests_table': tests_html,
        'column': None if metadata is None else metadata.name,
        'n_groups': n_groups,
        'figures': figures,
        'top_n': top_n,
    }
    q2templates.render(TEMPLATE, output_dir, context=context)
