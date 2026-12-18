import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent


def plot(frame, path):
    table = frame.sort_values('state')
    labels = table.index.to_series().replace({'Haematopoietic and Lymphoid':'Blood and lymphoid',
                                             'Peripheral Nervous System':'Peripheral nervous system'})
    fig, axes = plt.subplots(1, 3, figsize=(9.6, 4.1), sharey=True, layout='constrained')
    y = np.arange(len(table))
    axes[0].set_yticks(y, labels)
    for ax, col, title, unit, color in zip(
            axes, ['state','graph_gain','layer_difference'],
            ['A   Own RNA + cell state', 'B   Adding both RNA channels', 'C   Protein vs. RNA partners'],
            [r'Held-out $R^2$', r'Gain in $R^2$ (× 1,000)', r'Paired difference in $R^2$'],
            ['#264D73','#9B4C25','#10746C']):
        v = table[col] * (1000 if col == 'graph_gain' else 1)
        for i in y[::2]:
            ax.axhspan(i-.5, i+.5, color='#f0f3f6', zorder=-2)
        ax.axvline(0, lw=.85, color='#657785', zorder=0)
        ax.hlines(y, 0, v, color=color, lw=1.6)
        ax.scatter(v, y, s=27, c=color, zorder=3)
        ax.set_title(title, fontsize=10.5, weight='bold', pad=8)
        ax.spines[['top','right','left']].set_visible(False)
        ax.set_xlabel(unit, fontsize=10)
        ax.tick_params(axis='y', length=0, labelsize=10)
        ax.tick_params(axis='x', labelsize=9)
        ax.set_ylim(-.6,len(y)-.4)
    fig.savefig(path, metadata={'CreationDate':None})
    plt.close(fig)


def summarize(folder, output):
    scores = pd.read_csv(folder / 'scores.csv.gz')
    matched = pd.read_csv(folder / 'matched.csv.gz')
    random = pd.read_csv(folder / 'nulls.csv').groupby('draw').gain.mean()
    peer = pd.read_csv(folder / 'exposure.csv').set_index('tissue')
    lung = pd.read_csv(folder / 'removal.csv').set_index('group')
    overlap = scores.merge(matched, on=['gene','tissue'], validate='one_to_one')
    assert len(overlap) == len(matched) and len(random) == 200
    np.testing.assert_allclose(overlap.state_x, overlap.state_y, atol=1e-10)
    grouped = scores.groupby('tissue')
    by_tissue = pd.DataFrame(dict(count=grouped.size(), state=grouped.state.median(), own=grouped.own.median()))
    by_tissue['graph_gain'] = (scores.graph-scores.state).groupby(scores.tissue).median()
    for channel in ['complex','e3']:
        sub = scores[scores.stratum.isin(['both',channel+'_only'])]
        other = 'e3' if channel == 'complex' else 'complex'
        by_tissue[channel+'_gain'] = (sub.graph-sub[other]).groupby(sub.tissue).median()
    by_tissue['matched_count'] = matched.groupby('tissue').size()
    for measurement in ['rna','protein']:
        by_tissue[measurement+'_gain'] = (matched[measurement+'_0']-matched.state).groupby(matched.tissue).median()
    diff = matched.protein_0-matched.rna_0
    by_tissue['layer_difference'] = diff.groupby(matched.tissue).median()
    by_tissue['fraction_better'] = (diff > 0).groupby(matched.tissue).mean()
    by_tissue = by_tissue.join(peer)
    assert len(by_tissue) == 12 and not by_tissue.isna().any().any()
    by_tissue.to_csv(output / 'tissues.csv')
    plot(by_tissue, output / 'lineages.pdf')
    rng = np.random.default_rng(55031)
    bootstrap_indices = rng.integers(0, len(by_tissue), size=(5000,len(by_tissue)))
    tissue_values = by_tissue.drop(columns=['count','matched_count','targets','fraction_better'])
    low, high = np.quantile(tissue_values.to_numpy()[bootstrap_indices].mean(axis=1), [.025,.975], axis=0)
    table = pd.DataFrame(dict(estimate=tissue_values.mean(), low=low, high=high, positive=(tissue_values>0).sum()))
    table.to_csv(output / 'estimates.csv')
    stats = dict(pairs=len(scores), proteins=scores.gene.nunique(), matched=len(matched),
                 matched_proteins=matched.gene.nunique(), null_ge=(random>=by_tissue.graph_gain.mean()).sum(),
                 null_median=random.median(), sclc=lung.loc['SCLC','excess'],
                 other_lung=lung.loc['other','excess'])
    for k in ['rna','protein']:
        gains = matched[[f'{k}_{i}' for i in range(1,21)]].sub(matched.state,axis=0)
        draws = gains.groupby(matched.tissue).median().mean()
        stats[k+'_null_min'] = draws.min()
        stats[k+'_null_max'] = draws.max()
    return pd.concat([table.estimate,pd.Series(stats)])


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--refitted', action='store_true')
    args = parser.parse_args()
    source = ROOT / ('refitted' if args.refitted else 'scores')
    values = {}
    for mode in ['original','excluded']:
        out = ROOT / 'results' / mode
        out.mkdir(exist_ok=True, parents=True)
        values[mode] = summarize(source / mode, out)
    comparison = pd.DataFrame(values)
    comparison.to_csv(ROOT / 'results' / 'sensitivity.csv')
    print(comparison.to_string())
