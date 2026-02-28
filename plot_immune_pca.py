import pandas as pd
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
import numpy as np

# Load data
expr = pd.read_csv("GSE310742_analysis_ready.csv")
scores = pd.read_csv("AtheroSignal_ImmuneActivationScores.csv")

delta_cols = [c for c in expr.columns if "Delta" in c]
X = expr[delta_cols].values.T

X = StandardScaler().fit_transform(X)

pca = PCA(n_components=2)
Z = pca.fit_transform(X)

median_score = np.median(scores["ImmuneActivationScore"])
labels = ["High" if s >= median_score else "Low"
          for s in scores["ImmuneActivationScore"]]

plt.figure(figsize=(7,6))

for i, label in enumerate(labels):
    color = "#E63946" if label == "High" else "#1D3557"
    plt.scatter(Z[i,0], Z[i,1],
                s=140,
                color=color,
                edgecolor="black")

plt.xlabel("Immune PC1 (Activation Axis)", fontsize=12)
plt.ylabel("Immune PC2", fontsize=12)
plt.title("AtheroSignal Immune Activation Separation",
          fontsize=14)

plt.grid(False)
plt.tight_layout()
plt.savefig("AtheroSignal_PCA_Polished.png", dpi=300)
plt.show()
