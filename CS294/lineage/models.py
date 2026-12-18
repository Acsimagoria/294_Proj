import random

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import csr_matrix

MIN_TRAIN = 50
BASE_RIDGE = 0.05
MESSAGE_RIDGE = 0.25
GLOBAL_RIDGE = 0.05
N_PC = 8


def fold_features(data, train):
    x = data["x"]
    valid = np.isfinite(x[train])
    counts = np.maximum(1, valid.sum(axis=0))
    mean = np.nansum(x[train], axis=0) / counts
    centered = np.nan_to_num(x - mean, nan=0.0)
    sd = np.sqrt((centered[train] ** 2).sum(axis=0) / counts)
    xz = np.divide(centered, sd, out=np.zeros_like(centered), where=sd > 1e-8)
    background = xz[:, data["state"]]
    fit = background[train]
    k = min(N_PC, len(train) - 1, fit.shape[1])
    eig, u = eigh(fit @ fit.T, subset_by_index=[len(train) - k, len(train) - 1])
    pc = (background @ fit.T) @ u[:, ::-1]
    pc = pc * (np.sqrt(len(train)) / np.maximum(eig[::-1], 1e-12))
    return xz, pc


def graph_data(data):
    target = {g: i for i, g in enumerate(data["panel"].index)}
    source = {s: i for i, s in enumerate(data["features"])}
    edge_ids = []
    for rel in ("complex", "e3"):
        subset = data["edges"].loc[data["edges"].relation.eq(rel)]
        edge_ids.append([(target[t], source[s]) for t, s in subset[["target", "source"]].itertuples(index=False, name=None)])
    return edge_ids


def rewire(edges, own, seed):
    rng = random.Random(seed)
    current = list(edges)
    edge_set = set(current)
    original = set(edges)
    n = len(current)
    swaps = 0
    for _ in range(60 * n):
        if swaps >= 5 * n or n < 2:
            break
        i, j = rng.randrange(n), rng.randrange(n)
        a, b = current[i]
        c, d = current[j]
        if a == c or b == d or own[a] == d or own[c] == b:
            continue
        if (a, d) in edge_set or (c, b) in edge_set:
            continue
        edge_set.remove((a, b))
        edge_set.remove((c, d))
        edge_set.update(((a, d), (c, b)))
        current[i], current[j] = (a, d), (c, b)
        swaps += 1
    if n:
        old = np.asarray(edges)
        new = np.asarray(current)
        for col in (0, 1):
            np.testing.assert_array_equal(np.sort(old[:, col]), np.sort(new[:, col]))
        assert len(edge_set) == n and all(own[t] != s for t, s in current)
    return current, {"edges": n, "swaps": swaps, "fraction_retained": len(edge_set & original) / max(1, n)}


def message_matrices(edge_ids, n_genes, n_rna):
    matrices = []
    for edges in edge_ids:
        ar = np.array(edges, dtype=int).reshape(-1, 2)
        deg = np.bincount(ar[:, 0], minlength=n_genes)
        matrices.append(csr_matrix((1.0 / np.maximum(1, deg[ar[:, 0]]), (ar[:, 0], ar[:, 1])), shape=(n_genes, n_rna)))
    return matrices


def messages(x, graph):
    return [(mat @ x.T).T for mat in graph]


def small_ridge(data, x, pc, train, test, add=(), shared=False):
    y = data["y"][train].T
    mask = np.isfinite(y)
    count = mask.sum(axis=1)
    denom = np.maximum(count, 1)
    y_mean = np.nansum(y, axis=1) / denom
    yc = np.where(mask, y - y_mean[:, None], 0)
    y_sd = np.sqrt((yc * yc).sum(axis=1) / denom)
    y_norm = yc / np.where(y_sd > 1e-8, y_sd, 1)[:, None]
    usable = (count >= MIN_TRAIN) & (y_sd > 1e-8)
    n_proteins = len(count)
    parts = [x[:, data["own"]].T[:, :, None]]
    if pc is not None:
        parts.append(np.broadcast_to(pc, (n_proteins, *pc.shape)))
    parts.extend(v.T[:, :, None] for v in add)
    design = np.concatenate(parts, axis=2)
    design_train = design[:, train, :]
    x_mean = (design_train * mask[:, :, None]).sum(axis=1) / denom[:, None]
    design_train = (design_train - x_mean[:, None, :]) * mask[:, :, None]
    x_sd = np.sqrt((design_train * design_train).sum(axis=1) / denom[:, None])
    inv_sd = np.divide(1, x_sd, out=np.zeros_like(x_sd), where=x_sd > 1e-8)
    design_train *= inv_sd[:, None, :]
    normal_matrix = (design_train.transpose(0, 2, 1) @ design_train) / denom[:, None, None]
    n_features = design_train.shape[-1]
    n_channels = len(add)
    penalty = np.full(n_features, BASE_RIDGE)
    if n_channels:
        penalty[-n_channels:] = MESSAGE_RIDGE
    normal_matrix[:, np.arange(n_features), np.arange(n_features)] += penalty
    normal_rhs = (design_train.transpose(0, 2, 1) @ y_norm[:, :, None]) / denom[:, None, None]
    if shared and n_channels:
        support = (x_sd[:, -n_channels:] > 1e-8) & usable[:, None]
        coupling = np.zeros((n_proteins, n_features, n_channels))
        coupling[:, np.arange(n_features - n_channels, n_features), np.arange(n_channels)] = MESSAGE_RIDGE * support
        solved = np.linalg.solve(normal_matrix, np.concatenate([normal_rhs, coupling], axis=2))
        beta, response = solved[:, :, 0], solved[:, :, 1:]
        cross = coupling.transpose(0, 2, 1)
        system = np.diag(support.sum(axis=0) * (MESSAGE_RIDGE + GLOBAL_RIDGE)) - (cross @ response).sum(axis=0)
        target = (cross @ beta[:, :, None]).sum(axis=0).ravel()
        mu = np.linalg.solve(system + np.eye(n_channels) * 1e-12, target)
        beta += (response @ mu[:, None])[:, :, 0]
    else:
        beta = np.linalg.solve(normal_matrix, normal_rhs)[:, :, 0]
    pred = ((design[:, test] - x_mean[:, None, :]) * inv_sd[:, None, :]) @ beta[:, :, None]
    pred = pred[:, :, 0].T * y_sd + y_mean
    pred[:, ~usable] = np.nan
    return pred


