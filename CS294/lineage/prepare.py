import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from dataset import PROTEIN_FILE, read_inputs, unique_mapping
from models import graph_data


def prepare(source, output):
    data = read_inputs(source / 'data', 128)
    genes = pd.Index(data['panel'].index)
    cohort = data['cohort']
    diagnoses = pd.read_csv(
        source / 'extension/inputs/procan_cohort.csv'
    ).set_index('model_id')

    hgnc = pd.read_csv(source / 'data/hgnc.tsv.gz', sep='\t', low_memory=False)
    hgnc = hgnc[hgnc.status.eq('Approved') & hgnc.locus_group.eq('protein-coding gene')]
    accessions = hgnc[['uniprot_ids', 'symbol']].copy()
    accessions['uniprot_ids'] = accessions.uniprot_ids.str.split('|', regex=False)
    accessions = unique_mapping(accessions.explode('uniprot_ids'))

    protein_file = source / 'data' / PROTEIN_FILE
    headers = pd.read_csv(protein_file, sep='\t', nrows=0).columns[1:]
    mapping = pd.DataFrame({'header': headers})
    mapping['symbol'] = mapping.header.str.split('\x3b').str[0].map(accessions)
    mapping = mapping.dropna(subset=['symbol'])
    mapping = mapping[~mapping.symbol.duplicated(keep=False)].set_index('symbol')

    edges = data['edges']
    complex_links = edges[edges.relation.eq('complex') & edges.source.isin(mapping.index)]
    partners = sorted(set(complex_links.source))
    partner_index = {gene: i for i, gene in enumerate(partners)}
    target_index = {gene: i for i, gene in enumerate(genes)}
    rna_index = {gene: i for i, gene in enumerate(data['features'])}

    columns = mapping.loc[partners, 'header']
    protein = pd.read_table(protein_file, usecols=['Project_Identifier', *columns])
    protein = protein.set_index('Project_Identifier').loc[cohort.Project_Identifier, columns]
    partner_edges = [
        (target_index[t], partner_index[p])
        for t, p in complex_links[['target', 'source']].itertuples(index=False, name=None)
    ]
    complex_edges, e3_edges = graph_data(data)
    np.savez_compressed(
        output,
        x=data['x'],
        y=data['y'],
        state=data['state'],
        own=data['own'],
        gene=genes.to_numpy(str),
        tissue=cohort.lineage.to_numpy(str),
        sid=cohort.model_id.to_numpy(str),
        family=cohort.family.to_numpy(str),
        diagnosis=diagnoses.loc[cohort.model_id, 'cancer_type'].to_numpy(str),
        stratum=data['panel'].stratum.to_numpy(str),
        complex_edges=complex_edges,
        e3_edges=e3_edges,
        protein=protein.to_numpy(float),
        partner_edges=partner_edges,
        own_protein=np.array([partner_index.get(g, -1) for g in genes]),
        partner_rna=np.array([rna_index[g] for g in partners]),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('source', type=Path)
    parser.add_argument('--output', type=Path, default=Path(__file__).with_name('lineages.npz'))
    args = parser.parse_args()
    prepare(args.source, args.output)
