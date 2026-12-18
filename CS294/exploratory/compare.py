from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent


def compare(scores):
    keys = ['experiment', 'model', 'seed', 'group']
    assert not scores.duplicated(keys).any()
    assert scores.group.nunique() == 8
    assert set(scores.seed) == {17, 41, 97}

    rows = []
    for (experiment, model), data in scores.groupby(['experiment', 'model']):
        assert len(data) == 24
        delta = data.CCLE - data.linear_CCLE
        by_group = delta.groupby(data.group).mean()
        by_seed = delta.groupby(data.seed).mean()
        n_groups = (by_group > 0).sum()
        n_seeds = (by_seed > 0).sum()
        passes = delta.mean() >= 0.5 and n_groups >= 5 and (by_seed > 0).all()
        rows.append({
            'experiment': experiment,
            'model': model,
            'ProCan': data.ProCan.mean(),
            'CCLE': data.CCLE.mean(),
            'reference': data.linear_CCLE.mean(),
            'difference': delta.mean(),
            'groups': n_groups,
            'seeds': n_seeds,
            'passes': passes,
        })

    summary = pd.DataFrame(rows)
    assert len(summary) == 23
    return summary


if __name__ == '__main__':
    summary = compare(pd.read_csv(ROOT / 'group_scores.csv.gz'))
    output = ROOT / 'results'
    output.mkdir(exist_ok=True)
    summary.to_csv(output / 'models.csv', index=False)
    print(summary.round(3).to_string(index=False))
    print(int(summary.passes.sum()), 'of', len(summary), 'met the comparison rule')
