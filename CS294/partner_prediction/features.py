import numpy as np
from study import measured_center, TISSUES, eligible_pairs


def rna_prediction(data, train, test):
    rna = data['x'][np.r_[train, test]]
    n_train = len(train)
    complete = np.isfinite(rna[:n_train]).all(0)
    own = rna[:, data['ix']]
    own = ((own - own[:n_train].mean(0)) / own[:n_train].std(0).clip(.20)).clip(-5, 5)
    rna = np.ascontiguousarray(rna[:, complete])
    rna -= rna[:n_train].mean(0)
    sd = rna[:n_train].std(0)
    rna = np.nan_to_num(rna[:, sd > .05] / sd[sd > .05].clip(.20)).clip(-5, 5)
    groups = data['key'][train]
    for group in np.unique(groups):
        mask = groups == group
        rna[:n_train][mask] -= rna[:n_train][mask].mean(0)
    protein = data['y'][train]
    count = np.isfinite(protein).sum(0).clip(1)
    mean = np.nansum(protein, 0) / count
    scale = np.sqrt(np.nansum((protein - mean)**2, 0) / count).clip(.20).astype('f')
    mean = mean.astype('f')
    own_train = measured_center(np.where(np.isfinite(protein), own[:n_train], np.nan), groups)
    centered_protein = measured_center((protein-mean)/scale, groups)
    slope = ((own_train*centered_protein).sum(0) / ((own_train**2).sum(0)+.04*count)).astype('f')
    kernel = (rna @ rna[:n_train].T / rna.shape[1]).astype(float)
    weights = np.linalg.solve(kernel[:n_train] + np.eye(n_train)*2, kernel[n_train:].T).T
    fitted = slope*own[n_train:] + weights.astype('f') @ (centered_protein - own_train*slope)
    return fitted, own[n_train:], mean, scale


def crossfit(data, train, test):
    pred, rna, mean, scale = rna_prediction(data, train, test)
    tissues = data['site'][train]
    folds = [[], [], []]
    sizes = np.zeros(3)
    for tissue in sorted(set(tissues), key=lambda v: (-(tissues == v).sum(), v)):
        fold_index = sizes.argmin()
        folds[fold_index].append(tissue)
        sizes[fold_index] += (tissues == tissue).sum()
    fit = np.empty((len(train), len(data['genes'])), 'f')
    own = np.empty_like(fit)
    for fold in folds:
        hold = np.isin(tissues, fold)
        fold_prediction, fold_rna, fold_mean, fold_scale = rna_prediction(data, train[~hold], train[hold])
        fit[hold] = (fold_prediction*fold_scale + fold_mean - mean) / scale
        own[hold] = fold_rna
    return np.r_[fit, pred], np.r_[own, rna], mean, scale


def descriptors(values, predictors, groups, floor):
    centered = measured_center(values, groups)
    observed = np.isfinite(values)
    columns = [observed.mean(0)]
    for predictor in predictors:
        x = measured_center(np.where(observed, predictor[:len(values)], np.nan), groups)
        columns.append((x*centered).sum(0) / np.sqrt((x*x).sum(0)*(centered*centered).sum(0)).clip(floor))
    return columns


def inputs(cohort_data, train, test):
    targets, panel_ids = cohort_data['target'], cohort_data['panel']
    n_train = len(train)
    base, own, mean, sd = crossfit(cohort_data, train, test)
    training = (cohort_data['y'][train]-mean)/sd
    observed = (cohort_data['y'][test][:, panel_ids]-mean[panel_ids])/sd[panel_ids]
    residual = np.r_[training[:, panel_ids], observed] - base[:, panel_ids]
    train_protein = (training-base[:n_train]) + base[:n_train]
    groups = cohort_data['key'][train]
    graph = cohort_data['A'][targets]
    graph = graph / graph.sum(1, keepdims=True).clip(1e-8)
    neighbors = own @ graph.T
    target = np.stack([base[:, targets], own[:, targets], neighbors], -1).clip(-6, 6)
    target_info = descriptors(train_protein[:, targets], [own[:, targets], base[:, targets], neighbors], groups, 1e-5)
    target_info.append(np.log1p((graph > 0).sum(1))/4.)
    panel = np.stack([own[:, panel_ids], base[:, panel_ids], np.nan_to_num(residual), np.isfinite(residual)], -1).clip(-6, 6)
    panel_info = descriptors(train_protein[:, panel_ids], [own[:, panel_ids], base[:, panel_ids]], groups, 1e-7)
    labels = train_protein[:, targets]
    mask = np.isfinite(labels)
    i, j = np.triu_indices(n_train, 1)
    keep = (groups[i] == groups[j]) & mask.any(1)[i] & mask.any(1)[j]
    i, j = i[keep], j[keep]
    _, inverse, counts = np.unique(groups[i], return_inverse=True, return_counts=True)
    weights = 1 / np.sqrt(counts[inverse])
    data = [target, np.stack(target_info, 1), panel, np.stack(panel_info, 1),
            cohort_data['A'][targets][:, panel_ids], np.nan_to_num(labels), mask]
    return [x.astype('f') for x in data], (i, j, weights / weights.sum()), residual[:n_train]


def nearest_controls(data, residual):
    panel_ids = data['panel']
    linked = data['A'][data['target']][:, panel_ids] > 0
    partner = linked.argmax(1)
    features = np.stack([np.isfinite(residual).mean(0), np.nanstd(residual, axis=0)], 1).astype(float)
    features = (features-features.mean(0)) / features.std(0).clip(1e-7)
    distance = ((features[partner, None] - features[None])**2).sum(2)
    distance[linked | (data['A'][panel_ids[partner]][:, panel_ids] > 0)] = np.inf
    control = distance.argsort(axis=1, kind='stable')[:, :3]
    assert np.isfinite(np.take_along_axis(distance, control, 1)).all()
    return partner, control


def evaluation_pairs(data, train, test, seed):
    reference = ~np.isin(data['site'], TISSUES[:8])
    other_lines = np.setdiff1d(np.flatnonzero(data['site'] == data['site'][test[0]]), test)
    rng = np.random.default_rng(seed)
    removed_lines = np.concatenate([rng.choice(train[(data['source'][train] == source) & ~reference[train]],
                                      int((data['source'][other_lines] == source).sum()), replace=False)
                           for source in np.unique(data['source'])])
    alternative_train = np.r_[np.setdiff1d(train, removed_lines), other_lines]
    i, j, k, _, signs = eligible_pairs(data, train, test)
    valid = np.isfinite(data['y'][alternative_train][:, data['target']]).sum(0)[k] >= 40
    return i[valid], j[valid], k[valid], {name: v[valid] for name, v in signs.items()}
