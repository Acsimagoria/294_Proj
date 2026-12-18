from pathlib import Path
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
from models import fold_features, small_ridge, rewire, message_matrices, messages

ROOT = Path(__file__).resolve().parent


def connections(data):
    n_genes, n_transcripts = len(data['gene']), data['x'].shape[1]
    edges = [list(map(tuple, data[k].tolist())) for k in ['complex_edges', 'e3_edges']]
    real = message_matrices(edges, n_genes, n_transcripts)
    rewired = []
    for i in range(200):
        links = [rewire(e, data['own'], 73101 + 2*i + j)[0] for j, e in enumerate(edges)]
        rewired.append(message_matrices(links, n_genes, n_transcripts))
    pairs = list(map(tuple, data['partner_edges'].tolist()))
    matched = []
    for i in range(21):
        links = pairs if not i else rewire(pairs, data['own_protein'], 91099 + i)[0]
        rna = [(t, data['partner_rna'][s]) for t, s in links]
        matched.append((message_matrices([rna], n_genes, n_transcripts),
                        message_matrices([links], n_genes, data['protein'].shape[1])))
    return real, rewired, matched


def fit(data, graphs, clean):
    tissue = data['tissue']
    keep = data['sid'] != 'SIDM00053' if clean else np.ones(len(tissue), bool)
    real, rewired, matched = graphs
    frames, layers, nulls = [], [], []
    for name in sorted(set(tissue)):
        train = np.flatnonzero(keep & (tissue != name))
        test = np.flatnonzero(keep & (tissue == name))
        if len(test) < 12:
            continue
        print(name, len(train), len(test), flush=True)
        assert not np.intersect1d(data['family'][train], data['family'][test]).size
        x, pc = fold_features(data, train)
        y = data['y'][test]
        train_y = data['y'][train]
        sst = np.nansum((y - np.nansum(y, 0)/np.isfinite(y).sum(0).clip(1))**2, 0)
        valid = np.isfinite(train_y).sum(0) >= 50
        valid[valid] = np.nanstd(train_y[:, valid], 0) > 1e-8
        valid &= (np.isfinite(y).sum(0) >= 10) & (sst > 1e-12) & (data['stratum'] != 'neither')

        def score(add=(), state=True):
            p = small_ridge(data, x, pc if state else None, train, test, add, shared=True)
            assert np.isfinite(p[:, valid]).all()
            return 1 - np.nansum((y-p)**2, 0) / sst.clip(1e-12)

        complex_rna, ligase_rna = messages(x, real)
        baseline = score()
        frame = pd.DataFrame(dict(tissue=name, gene=data['gene'], stratum=data['stratum'],
                                  own=score(state=False), state=baseline, graph=score([complex_rna, ligase_rna]),
                                  complex=score([complex_rna]), e3=score([ligase_rna])))
        frames.append(frame[valid])
        for i, graph in enumerate(rewired, 1):
            change = score(messages(x, graph)) - baseline
            nulls.append((name, i, np.median(change[valid])))
        protein = data['protein']
        count = np.isfinite(protein[train]).sum(0).clip(1)
        centered = np.nan_to_num(protein - np.nansum(protein[train], 0)/count)
        sd = np.sqrt((centered[train]**2).sum(0)/count)
        standardized = np.divide(centered, sd, out=np.zeros_like(centered), where=sd > 1e-8)
        matched_targets = valid & np.isin(data['stratum'], ['complex_only','both'])
        matched_targets &= np.isin(np.arange(len(valid)), data['partner_edges'][:, 0])
        layer = dict(tissue=name, gene=data['gene'], state=baseline)
        for i, (rna_graph, protein_graph) in enumerate(matched):
            layer[f'rna_{i}'] = score(messages(x, rna_graph))
            layer[f'protein_{i}'] = score(messages(standardized, protein_graph))
        layers.append(pd.DataFrame(layer)[matched_targets])
    output = ROOT / 'refitted' / ('excluded' if clean else 'original')
    output.mkdir(exist_ok=True, parents=True)
    pd.concat(frames).to_csv(output / 'scores.csv.gz', index=False)
    pd.concat(layers).to_csv(output / 'matched.csv.gz', index=False)
    pd.DataFrame(nulls, columns=['tissue', 'draw', 'gain']).to_csv(output / 'nulls.csv', index=False)


if __name__ == '__main__':
    with np.load(ROOT / 'lineages.npz') as arrays, threadpool_limits(limits=1):
        a = dict(arrays)
        graphs = connections(a)
        for clean in [True, False]:
            fit(a, graphs, clean)
