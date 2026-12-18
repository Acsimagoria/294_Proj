import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
from models import fold_features, small_ridge, message_matrices, messages
from refit import ROOT


def score(y, p):
    observed = np.isfinite(y) & np.isfinite(p)
    n = observed.sum(0)
    y = np.where(observed, y, 0)
    mean = y.sum(0)/n.clip(1)
    sst = np.where(observed, (y - mean)**2, 0).sum(0)
    sse = np.where(observed, (y - p)**2, 0).sum(0)
    return np.where((n >= 10) & (sst > 1e-10), 1-sse/sst.clip(1e-10), np.nan)


def exposure(data, keep):
    graph = message_matrices([data['complex_edges'], data['e3_edges']], len(data['gene']), data['x'].shape[1])
    labels = data['tissue']
    names = sorted(t for t in set(labels) if ((labels == t) & keep).sum() >= 12)
    rows = []
    for fold, name in enumerate(names):
        test = np.flatnonzero(labels == name)
        train = np.flatnonzero((labels != name) & keep)
        y = data['y'][test]

        def predict(fit, held):
            x, pc = fold_features(data, fit)
            return small_ridge(data, x, pc, fit, held, messages(x, graph), shared=True)

        baseline = score(y, predict(train, test))
        exposed = np.full_like(y, np.nan)
        rng = np.random.default_rng(80400 + fold)
        for part in np.array_split(rng.permutation(len(test)), 5):
            held = test[part]
            peers = np.setdiff1d(test, held)
            fit = np.sort(np.r_[rng.choice(train, len(train)-len(peers), replace=False), peers])
            assert len(fit) == len(train) and not np.intersect1d(fit, held).size
            exposed[part] = predict(fit, held)
        valid = np.all(np.isfinite(exposed) | ~np.isfinite(y), axis=0)
        valid &= np.isfinite(baseline) & (data['stratum'] != 'neither')
        diff = score(y, exposed) - baseline
        rows.append([name, valid.sum(), np.median(diff[valid])])
    return pd.DataFrame(rows, columns=['tissue', 'targets', 'peer_gain'])


def removals(data, keep):
    cohort = dict(data)
    for key in ['x', 'y']:
        cohort[key] = data[key].astype('f').astype(float)
    lung = cohort['tissue'] == 'Lung'
    small = cohort['diagnosis'] == 'Small Cell Lung Carcinoma'
    test = np.flatnonzero(cohort['tissue'] == 'Peripheral Nervous System')
    assert (cohort['diagnosis'][test] == 'Neuroblastoma').all()
    train = np.setdiff1d(np.flatnonzero(keep), test)
    pool = train[~lung[train]]

    def fit(lines):
        x, pc = fold_features(cohort, lines)
        return score(cohort['y'][test], small_ridge(cohort, x, pc, lines, test))

    full = fit(train)

    def cost(removed):
        return np.nanmedian(full - fit(np.setdiff1d(train, removed)))

    rng = np.random.default_rng(1101)
    rows = []
    for group, mask in [('SCLC', small), ('other', ~small)]:
        removed = np.flatnonzero(lung & mask)
        loss = cost(removed)
        null = np.array([cost(rng.choice(pool, len(removed), replace=False)) for _ in range(50)])
        rows.append([group, len(removed), loss, null.mean(), loss-null.mean(), (1+(null>=loss).sum())/51])
    return pd.DataFrame(rows, columns=['group','n','loss','random','excess','p'])


if __name__ == '__main__':
    with np.load(ROOT / 'lineages.npz') as archive, threadpool_limits(limits=1):
        a = dict(archive)
        for mode in ['original','excluded']:
            keep = np.ones(len(a['sid']), bool) if mode == 'original' else a['sid'] != 'SIDM00053'
            folder = ROOT / 'refitted' / mode
            folder.mkdir(exist_ok=True, parents=True)
            peer = exposure(a, keep)
            peer.to_csv(folder / 'exposure.csv', index=False)
            print(mode, peer.targets.sum(), peer.peer_gain.mean(), flush=True)
            lung = removals(a, keep)
            lung.to_csv(folder / 'removal.csv', index=False)
            print(lung.to_string(), flush=True)
