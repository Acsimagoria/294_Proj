from collections import defaultdict
from pathlib import Path
import csv
import gzip
import hashlib

import numpy as np
import pandas as pd


RNA_FILE = "rnaseq_merged_rsem_tpm_20260323.csv.gz"
PROTEIN_FILE = "procan_log_intensity.tsv.gz"


def hash_order(names, seed):
    return sorted(names, key=lambda s: hashlib.sha256(f"{seed}|{s}".encode()).digest())


def unique_mapping(pairs):
    pairs = pairs.dropna().drop_duplicates()
    unique = pairs.loc[~pairs.iloc[:, 0].duplicated(keep=False)]
    return dict(unique.itertuples(index=False, name=None))


def related_models(passports):
    parents = {}

    def root(key):
        while parents.setdefault(key, key) != key:
            parents[key] = parents[parents[key]]
            key = parents[key]
        return key

    for model, patient, parent in passports[["model_id", "patient_id", "parent_id"]].itertuples(index=False, name=None):
        for relative in (patient, parent):
            if pd.notna(relative):
                left, right = root(model), root(relative)
                parents[max(left, right)] = min(left, right)
    return {model: root(model) for model in passports.model_id}


def read_inputs(data_dir, per_stratum):
    data_dir = Path(data_dir)
    hgnc = pd.read_csv(data_dir / "hgnc.tsv.gz", sep="\t", low_memory=False)
    hgnc = hgnc.loc[hgnc.status.eq("Approved") & hgnc.locus_group.eq("protein-coding gene")]
    ensembl = unique_mapping(hgnc[["ensembl_gene_id", "symbol"]])
    accessions = hgnc[["uniprot_ids", "symbol"]].copy()
    accessions["uniprot_ids"] = accessions.uniprot_ids.str.split("|", regex=False)
    accessions = unique_mapping(accessions.explode("uniprot_ids"))

    rna_path = data_dir / RNA_FILE
    with gzip.open(rna_path, "rt", newline="") as stream:
        reader = csv.reader(stream)
        ids, _, sources, fields = [next(reader) for _ in range(4)]
    assert ids[0] == "model_id" and sources[0] == "data_source" and fields[1] == "ensembl_gene_id"
    catalog = pd.DataFrame({"model_id": ids[3:], "source": sources[3:]})
    if catalog.model_id.duplicated().any():
        raise ValueError("The RNA release contains duplicated model IDs.")
    atlas = pd.read_table(data_dir / "procan_models.tsv.gz").rename(columns={"SIDM": "model_id", "Tissue_type": "lineage"})
    passports = pd.read_csv(data_dir / "passport_models_20261013.csv.gz", low_memory=False)
    cohort = atlas.merge(catalog, on="model_id", validate="one_to_one")
    audit = {"atlas_models": len(atlas), "matched_any_rna": len(cohort),
             "matched_sanger_rna": int(cohort.source.eq("Sanger").sum())}
    cohort = cohort.loc[cohort.source.eq("Sanger"), ["model_id", "lineage", "Cell_line", "Project_Identifier"]].copy()
    cohort["family"] = cohort.model_id.map(related_models(passports))
    if cohort[["family", "lineage"]].isna().any().any():
        raise ValueError("Missing tissue or model-family annotation in the pinned release.")
    cohort = cohort.sort_values("model_id").drop_duplicates("family").reset_index(drop=True)
    audit["after_family_dedup"] = len(cohort)
    sample_set = set(cohort.model_id)
    positions = [i for i, model in enumerate(ids) if i >= 3 and model in sample_set]
    rna = pd.read_csv(rna_path, header=None, skiprows=4, usecols=[1, *positions], low_memory=False)
    rna.columns = ["ensembl", *[ids[i] for i in positions]]
    rna["symbol"] = rna.pop("ensembl").map(ensembl)
    rna = rna.dropna(subset=["symbol"])
    rna = rna.loc[~rna.symbol.duplicated(keep=False)].set_index("symbol")
    rna = rna.loc[:, cohort.model_id].T
    rna_genes = set(rna.columns)

    protein_head = pd.read_csv(data_dir / PROTEIN_FILE, sep="\t", nrows=0).columns[1:]
    mapping = pd.DataFrame({"source_header": protein_head})
    mapping["uniprot"] = mapping.source_header.str.split("\x3b").str[0]
    mapping["symbol"] = mapping.uniprot.map(accessions)
    mapped = mapping.dropna(subset=["symbol"])
    mapped = mapped.loc[~mapped.symbol.duplicated(keep=False)].set_index("symbol")
    candidates = set(mapped.index) & rna_genes
    audit.update(protein_columns=len(mapping), single_symbol_protein_genes=len(mapped),
                 unique_coding_rna_genes=len(rna_genes), matchable_target_genes=len(candidates))

    partners, ligases = defaultdict(set), defaultdict(set)
    corum = pd.read_table(data_dir / "corum_human.tsv.gz")
    for row in corum.loc[corum.organism.eq("Human")].itertuples():
        members = {accessions.get(ac.strip()) for ac in str(row.subunits_uniprot_id).split("\x3b")} & rna_genes
        for target in members & candidates:
            partners[target].update(members - {target})

    ubi = pd.read_table(data_dir / "ubibrowser_literature_e3.tsv.gz")
    ubi = ubi.loc[ubi.species.eq("H.sapiens") & ubi.SOURCE.eq("MEDLINE")]
    for source_ac, target_ac in ubi[["SwissProt AC (E3)", "SwissProt AC (Substrate)"]].itertuples(index=False, name=None):
        source, target = accessions.get(source_ac), accessions.get(target_ac)
        if source in rna_genes and target in candidates and source != target:
            ligases[target].add(source)

    strata = defaultdict(list)
    for gene in sorted(candidates):
        label = ("both" if ligases[gene] else "complex_only") if partners[gene] else ("e3_only" if ligases[gene] else "neither")
        strata[label].append(gene)
    selected = [(g, s) for s, members in sorted(strata.items())
                for g in hash_order(members, "CS294-panel-v1")[:per_stratum]]
    panel = pd.DataFrame(sorted(selected), columns=["gene", "stratum"]).set_index("gene")
    panel["uniprot"] = mapped.loc[panel.index, "uniprot"]
    panel["complex_degree"] = [len(partners[g]) for g in panel.index]
    panel["e3_degree"] = [len(ligases[g]) for g in panel.index]
    audit["candidate_strata"] = {k: len(v) for k, v in sorted(strata.items())}

    state_genes = hash_order(rna_genes, "CS294-state-v1")[:1024]
    edges = [(g, s, rel) for g in panel.index for rel, links in (("complex", partners), ("e3", ligases))
             for s in sorted(links[g])]
    edges = pd.DataFrame(edges, columns=["target", "source", "relation"])
    features = sorted(set(panel.index) | set(state_genes) | set(edges.source))
    values = rna.loc[cohort.model_id, features].to_numpy(dtype=np.float64)
    if np.isinf(values).any() or np.nanmin(values) < 0:
        raise ValueError("Expected nonnegative released log2(TPM+1) values or missing.")
    x = values
    lookup = {name: i for i, name in enumerate(features)}

    cols = mapped.loc[panel.index, "source_header"]
    protein = pd.read_table(data_dir / PROTEIN_FILE, usecols=["Project_Identifier", *cols])
    protein = protein.set_index("Project_Identifier").loc[cohort.Project_Identifier, cols]
    y = protein.to_numpy(dtype=np.float64)
    if np.isinf(y).any():
        raise ValueError("Unexpected infinite protein intensity.")
    audit["panel_genes"] = len(panel)
    audit["observed_protein_cells"] = int(np.isfinite(y).sum())
    audit["possible_protein_cells"] = y.size
    audit["state_genes"] = len(state_genes)
    return dict(x=x, y=y, cohort=cohort, panel=panel, edges=edges, features=features, audit=audit,
                own=np.array([lookup[g] for g in panel.index]),
                state=np.array([lookup[g] for g in state_genes]))
