import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from sklearn.preprocessing import StandardScaler

# Load data
expr = pd.read_csv("GSE310742_analysis_ready.csv")
drivers = pd.read_csv("AtheroSignal_TopGeneDrivers_WithSymbols.csv")
scores = pd.read_csv("AtheroSignal_ImmuneActivationScores.csv")

# Keep genes with symbols
drivers = drivers[drivers["HGNC_Symbol"].notna()]

# Top 30 genes
top_genes = drivers.sort_values("Abs_Loading", ascending=False).head(30)
gene_ids = top_genes["Gene"].values

# Use only Delta columns (exclude Delta_Mean)
delta_cols = [c for c in expr.columns if "Delta_P" in c]

# Subset expression
subset = expr[expr["Gene"].isin(gene_ids)]
subset = subset.set_index("Gene")
subset = subset.loc[gene_ids]

X = subset[delta_cols].values

# Z-score normalize per gene
X = StandardScaler().fit_transform(X)

# Order samples by immune activation score
ordered_samples = scores.sort_values("ImmuneActivationScore")["Sample"].values
ordered_cols = [col for s in ordered_samples for col in delta_cols if s in col]

X = subset[ordered_cols].values
X = StandardScaler().fit_transform(X)

# Plot
plt.figure(figsize=(9,7))
plt.imshow(X, aspect='auto', cmap='RdBu_r', vmin=-2.5, vmax=2.5)

plt.colorbar(label="Z-scored Expression")
plt.yticks(range(len(top_genes)), top_genes["HGNC_Symbol"], fontsize=9)
plt.xticks(range(len(ordered_cols)), ordered_samples, rotation=90, fontsize=8)

plt.title("AtheroSignal Immune Driver Heatmap\nSamples Ordered by Activation Score")

plt.tight_layout()
plt.savefig("AtheroSignal_Immune_Heatmap_Polished.png", dpi=300)
plt.show()
