#!/usr/bin/env python3

import os
import numpy as np
import pandas as pd

from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import LeaveOneOut
from sklearn.metrics import accuracy_score, roc_auc_score


def variance_filter(X, top_k):
    variances = np.var(X, axis=0)
    idx = np.argsort(variances)[::-1][:top_k]
    return idx


def main():

    print("\nStarting AtheroSignal (Immune PCA Refined Build)...\n")

    # ----------------------------
    # LOAD EXPRESSION
    # ----------------------------
    expr = pd.read_csv("GSE310742_analysis_ready.csv")

    gene_col = expr.columns[0]
    genes = expr[gene_col].astype(str)

    delta_cols = [c for c in expr.columns if c.startswith("Delta_P")]
    X = expr[delta_cols].to_numpy(dtype=float).T

    # ----------------------------
    # LOAD HGNC
    # ----------------------------
    if not os.path.exists("hgnc_complete_set.txt"):
        print("HGNC file not found.")
        return

    hgnc = pd.read_csv("hgnc_complete_set.txt", sep="\t", low_memory=False)

    id_to_symbol = dict(
        zip(hgnc["ensembl_gene_id"].astype(str), hgnc["symbol"])
    )

    genes_symbol = genes.map(id_to_symbol)

    # ----------------------------
    # IMMUNE KEYWORDS
    # ----------------------------
    immune_keywords = [
        "STAT", "IFN", "IL", "TNF", "NLR",
        "TLR", "CD", "CXCL", "CCL",
        "HCK", "FGR", "BST",
        "INTERFERON", "CHEMOKINE",
        "IMMUNE", "LEUKOCYTE"
    ]

    def is_immune(symbol):
        if pd.isna(symbol):
            return False
        symbol = symbol.upper()
        return any(k in symbol for k in immune_keywords)

    immune_mask = genes_symbol.apply(is_immune)
    immune_X = X[:, immune_mask]

    print("Immune genes before refinement:", immune_X.shape[1])

    # ----------------------------
    # VARIANCE REFINEMENT
    # ----------------------------
    top_k = 300
    keep_idx = variance_filter(immune_X, top_k=top_k)
    immune_X_refined = immune_X[:, keep_idx]

    print("Immune genes after variance filter:", immune_X_refined.shape[1])

    # ----------------------------
    # SCALE
    # ----------------------------
    scaler = StandardScaler()
    Xs = scaler.fit_transform(immune_X_refined)

    # ----------------------------
    # PCA
    # ----------------------------
    pca = PCA(n_components=min(5, Xs.shape[0]-1), random_state=42)
    Z = pca.fit_transform(Xs)

    print("Immune PC1 explains:", round(pca.explained_variance_ratio_[0] * 100, 2), "%")

    # ----------------------------
    # LABELS
    # ----------------------------
    score = Z[:, 0]
    y = (score >= np.median(score)).astype(int)

    print("High activation samples:", y.sum())
    print("Low activation samples:", len(y) - y.sum())

    # ----------------------------
    # LOOCV
    # ----------------------------
    print("\nRunning LOOCV logistic regression...")

    clf = LogisticRegression(max_iter=5000)
    loo = LeaveOneOut()

    y_true, y_pred, y_prob = [], [], []

    for train, test in loo.split(Z):
        clf.fit(Z[train], y[train])
        pred = clf.predict(Z[test])[0]
        prob = clf.predict_proba(Z[test])[0, 1]

        y_true.append(y[test][0])
        y_pred.append(pred)
        y_prob.append(prob)

    acc = accuracy_score(y_true, y_pred)
    auc = roc_auc_score(y_true, y_prob)

    print("LOOCV Accuracy:", round(acc, 3))
    print("LOOCV AUC:", round(auc, 3))

    print("\nImmune PCA refined build complete.\n")


if __name__ == "__main__":
    main()
