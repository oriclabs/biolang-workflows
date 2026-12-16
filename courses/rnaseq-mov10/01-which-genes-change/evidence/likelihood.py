"""Which of two dispersions fits each gene better?

    python likelihood.py <counts.txt.gz> <ours.csv> <theirs.csv>

ours.csv and theirs.csv have the columns gene and dispersion: the gene-wise estimates, before the
curve. From BioLang: nb_fit(...).genes (gene_dispersion). From DESeq2: mcols(dds)$dispGeneEst after
estimateDispersionsGeneEst(dds). From PyDESeq2: dds.var["genewise_dispersions"].
"""
import sys

import numpy as np
import pandas as pd
from scipy.special import gammaln

GROUPS = [[0, 1], [2, 3, 4], [5, 6, 7]]  # knockdown, overexpression, control


def likelihood(k, s, d):
    """The Cox-Reid adjusted log-likelihood of dispersion d, with one mean for each group."""
    q, r = k / s, 1 / d
    mu = np.empty(len(k))
    for g in GROUPS:
        mu[g] = q[g].mean()
    mu = np.maximum(mu * s, 0.5)
    fit = (gammaln(k + r) - gammaln(r) - k * np.log(mu + r) - r * np.log1p(mu * d) + k * np.log(mu)).sum()
    w = mu / (1 + mu * d)
    return fit - 0.5 * sum(np.log(w[g].sum()) for g in GROUPS)


counts = pd.read_csv(sys.argv[1], sep="\t", index_col=0)
ours, theirs = (pd.read_csv(f, index_col="gene")["dispersion"] for f in sys.argv[2:4])
logs = np.log(counts[(counts > 0).all(axis=1)])
size = np.exp(logs.sub(logs.mean(axis=1), axis=0).median()).to_numpy()
same, gains = 0, []
for gene, k in counts.iterrows():
    a, b = ours.get(gene), theirs.get(gene)
    if not (a > 0 and b > 0):
        continue
    if abs(a - b) <= 1e-3 * max(a, b):
        same += 1
    else:
        k = k.to_numpy(float)
        gains.append(likelihood(k, size, a) - likelihood(k, size, b))
gains = np.array(gains)
print(f"the same {same}, different {len(gains)}: ours fits better {(gains > 1e-6).sum()}, theirs {(gains < -1e-6).sum()}")
