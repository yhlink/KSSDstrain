import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

df_mlst = pd.read_csv("KSSDstrain_MLST_compare_results/KSSDstrain_MLST_NMI_summary.tsv", sep="\t")
df_chewbbaca = pd.read_csv("KSSDstrain_chewBBACA_compare_results/KSSDstrain_chewBBACA_NMI_summary.tsv", sep="\t")
df_snp_cluster = pd.read_csv("snp_cluster_data/KSSDstrain_SNP_cluster_compare_results/KSSDstrain_SNP_cluster_NMI_summary.tsv", sep="\t")

mlst_nmi = df_mlst["NMI"].tolist()
chewbbaca_nmi = df_chewbbaca['NMI'].tolist()
snp_cluster_nmi = df_snp_cluster['NMI'].tolist()
print(mlst_nmi)
print(chewbbaca_nmi)
print(snp_cluster_nmi)

data = {
    "Species": ["Acinetobacter baumannii", "Listeria monocytogenes", "Streptococcus pyogenes", "Campylobacter_D jejuni",
                "Streptococcus pneumoniae"],
    "MLST": mlst_nmi,
    "chewBBACA (cgMLST)": chewbbaca_nmi,
    "SNP cluster": snp_cluster_nmi,
}

df = pd.DataFrame(data)

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 8,
    "axes.linewidth": 0.6,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

palette = {
    "MLST": "#E7A77E",
    "chewBBACA (cgMLST)": "#80D7FF",
    "SNP cluster": "#009E73",
}

species = df["Species"].values
methods = ["MLST", "chewBBACA (cgMLST)", "SNP cluster"]

x = np.arange(len(species))
bar_width = 0.2
offsets = [-bar_width, 0, bar_width]

fig, ax = plt.subplots(figsize=(7.2, 4.0), dpi=300)

for i, method in enumerate(methods):
    ax.bar(
        x + offsets[i],
        df[method],
        width=bar_width,
        label=method,
        color=palette[method],
        edgecolor="black",
        linewidth=0.5,
        zorder=2,
    )

ax.set_ylabel("NMI")
# ax.set_xlabel("Species")
ax.set_title("Comparison of NMI between KSSDstrain and other tools", fontsize=9, pad=18)
ax.set_xticks(x)
ax.set_xticklabels(species, rotation=45)
ax.set_ylim(0.50, 1.0)
ax.set_yticks(np.arange(0.50, 1.01, 0.05))

ax.legend(
    frameon=False,
    ncol=3,
    loc="upper center",
    bbox_to_anchor=(0.5, 1.12),
    handlelength=1.2,
    columnspacing=1.2,
)

ax.grid(axis="y", color="#E6E6E6", linewidth=0.7, zorder=1)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.tick_params(axis="both", length=3, width=0.8)

fig.tight_layout()
fig.savefig("NMI.png", dpi=600, bbox_inches="tight")
fig.savefig("NMI.pdf", bbox_inches="tight")
plt.show()
