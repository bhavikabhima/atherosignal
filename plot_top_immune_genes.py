import pandas as pd
import matplotlib.pyplot as plt

df = pd.read_csv("AtheroSignal_TopGeneDrivers_WithSymbols.csv")
df = df[df["HGNC_Symbol"].notna()]

df_pos = df.sort_values("PC1_Loading", ascending=False).head(8)
df_neg = df.sort_values("PC1_Loading", ascending=True).head(8)

combined = pd.concat([df_pos, df_neg])

plt.figure(figsize=(7,6))

colors = ["#E63946" if x > 0 else "#1D3557"
          for x in combined["PC1_Loading"]]

plt.barh(combined["HGNC_Symbol"],
         combined["PC1_Loading"],
         color=colors)

plt.xlabel("Immune PC1 Loading", fontsize=12)
plt.title("Top Immune Drivers of Activation Axis",
          fontsize=14)

plt.gca().invert_yaxis()
plt.tight_layout()
plt.savefig("AtheroSignal_Drivers_Polished.png", dpi=300)
plt.show()
