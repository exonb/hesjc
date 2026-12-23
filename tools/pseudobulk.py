#!/usr/bin/env python3
"""Pseudobulk tables for `hesjc decon ref` from an annotated single-cell data set (.h5ad).

  python pseudobulk.py cells.h5ad --type cell_type --donor donor_id -o pseudobulk [--cond condition] [--layer counts]

Writes OUT/<type>/pseudobulk.csv and samples.csv, or OUT/<condition>/<type>/... with --cond.
Needs anndata, scipy, pandas and numpy. The counts must be raw UMI counts, not normalised or log values.
"""
import argparse, re
from pathlib import Path
import anndata, numpy as np, pandas as pd, scipy.sparse as sp

a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
a.add_argument("h5ad")
a.add_argument("--type", required=True, help="column of obs with the cell type")
a.add_argument("--donor", required=True, help="column of obs with the donor (or animal, or library)")
a.add_argument("--cond", help="column of obs with the condition")
a.add_argument("--layer", help="layer with the raw counts (default: raw.X when there is one, else X)")
a.add_argument("--symbol", help="column of var with the gene symbol (default: the gene id)")
a.add_argument("--min-cells", type=int, default=10, help="leave out a donor with fewer cells of a type (default 10)")
a.add_argument("-o", "--out", required=True)
a = a.parse_args()

d = anndata.read_h5ad(a.h5ad)
src = d.raw if a.layer is None and d.raw is not None else d
x = sp.csr_matrix(d.layers[a.layer] if a.layer else src.X)
if x.nnz and (x.data[:100000] % 1 != 0).any():
    raise SystemExit("these are not raw counts (values with a fraction): choose the layer with --layer")
genes = pd.DataFrame({"gene_id": src.var_names, "gene_symbol": src.var[a.symbol].astype(str).values if a.symbol else src.var_names})

cols = [a.type, a.donor] + ([a.cond] if a.cond else [])
key = d.obs[cols].astype("string").reset_index(drop=True).dropna()
name = lambda s: re.sub(r'[\\/:*?"<>|\s]+', "_", str(s)).strip("_.")
for group, part in key.groupby(cols[2:] + cols[:1]):
    *cond, cell = group if isinstance(group, tuple) else (group,)
    code, donors = pd.factorize(part[a.donor], sort=True)
    cells = np.bincount(code)
    keep = np.flatnonzero(cells >= a.min_cells)
    if not len(keep):
        print(f"left out: {' '.join(map(str, [*cond, cell]))} (no donor with {a.min_cells} cells)")
        continue
    member = sp.csr_matrix((np.ones(len(part)), (code, part.index)), shape=(len(donors), x.shape[0]))
    m = np.asarray((member @ x).todense())[keep].T.astype(np.int64)
    out = Path(a.out, *map(name, cond), name(cell))
    out.mkdir(parents=True, exist_ok=True)
    ids = [str(donors[k]) for k in keep]
    pd.concat([genes, pd.DataFrame(m, columns=ids)], axis=1).to_csv(out / "pseudobulk.csv", index=False)
    pd.DataFrame({"sample": ids, "cells": cells[keep], "umi": m.sum(0)}).to_csv(out / "samples.csv", index=False)
    print(f"{out}: {len(ids)} donors, {cells[keep].sum()} cells")
