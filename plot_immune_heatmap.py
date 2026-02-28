import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from sklearn.preprocessing import StandardScaler

print("\nStarting polished immune heatmap build...\n")

# -----------------------------
# Load files
# -----------------------------
expr = pd.read_csv("GSE310742_analysis_ready.csv")
drivers = pd.read_csv("AtheroSignal_TopGeneDrivers_WithSymbols.csv")
scores = pd.read_csv("AtheroSignal_ImmuneActivationScores.csv")

# -----------------------------
# Keep genes with valid symbols
# -----------------------------
drivers = drivers[drivers["HGNC_Symbol"].notna()]

# Top 30 strongest immune drivers
top_genes = drivers.sort_values("Abs_Loading", ascending=False).head(30)

gene_ids = top_genes["Gene"].values
gene_symbols = top_genes["HGNC_Symbol"].values

# -----------------------------
# STRICT Delta column filter
# (This permanently removes Delta_Mean)
# -----------------------------
delta_cols = [
    "Delta_P4", "Delta_P5", "Delta_P6", "Delta_P7",
    "Delta_P8", "Delta_P10", "Delta_P11",
    "Delta_P12", "Delta_P18", "Delta_P19", "Delta_P21"
]

# -----------------------------
# Subset expression matrix
# -----------------------------
subset = expr[expr["Gene"].isin(gene_ids)]
subset = subset.set_index("Gene")
subset = subset.loc[gene_ids]

X = subset[delta_cols].values

# -----------------------------
# Z-score normalize per gene
# -----------------------------
scaler = StandardScaler()
X = scaler.fit_transform(X)

# -----------------------------
# Order samples by activation score
# -----------------------------
scores_sorted = scores.sort_values("ImmuneActivationScore")
ordered_samples = scores_sorted["Sample"].values

# Match delta columns to ordered samples
ordered_cols = []
for sample in ordered_samples:
    for col in delta_cols:
        if sample in col:
            ordered_cols.append(col)

X = subset[ordered_cols].values
X = scaler.fit_transform(X)

# -----------------------------
# Plot heatmap
# -----------------------------
plt.figure(figsize=(9, 7))

heatmap = plt.imshow(
    X,
    aspect="auto",
    cmap="RdBu_r",
    vmin=-2.5,
    vmax=2.5
)

plt.colorbar(label="Z-scored Expression")

plt.yticks(range(len(gene_symbols)), gene_symbols, fontsize=9)
plt.xticks(range(len(ordered_samples)), ordered_samples, rotation=90, fontsize=8)

plt.title("AtheroSignal Immune Driver Heatmap\nSamples Ordered by Activation Score", fontsize=12)

plt.tight_layout()
plt.savefig("AtheroSignal_Immune_Heatmap_Polished.png", dpi=300)
plt.show()

print("\nPolished immune heatmap complete.\n")