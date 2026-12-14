#!/usr/bin/env python3

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

SPECIES = "Acinetobacter baumannii"

FILES = {
    "MLST": "acinetobacter_baumannii_MLST_runtime_memory.txt",
    "chewBBACA": "acinetobacter_baumannii_chewBBACA_runtime_memory.txt",
    "KSSDstrain": "acinetobacter_baumannii_KSSDstrain_runtime_memory.txt",
}

OUTPUT_PNG = "acinetobacter_baumannii_three_methods_runtime_memory.png"
OUTPUT_PDF = "acinetobacter_baumannii_three_methods_runtime_memory.pdf"

COLS = [
    "dataset_size",
    "iteration",
    "elapsed_sec",
    "sys_sec",
    "user_sec",
    "cpu_percent",
    "max_rss_kb",
    "exit_status",
]

COLORS = {
    "MLST": "#E7A77E",
    "chewBBACA": "#80D7FF",
    "KSSDstrain": "#AEEBC6",
}
# SNP cluster: #C3A2E7

def read_time_file(path, method):
    df = pd.read_csv(path, sep="\t", names=COLS)

    for col in ["dataset_size", "iteration", "elapsed_sec", "max_rss_kb", "exit_status"]:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    df = df.dropna(subset=["dataset_size", "elapsed_sec", "max_rss_kb", "exit_status"])
    df = df[df["exit_status"] == 0].copy()

    df["dataset_size"] = df["dataset_size"].astype(int)
    df["runtime_min"] = df["elapsed_sec"] / 60
    df["memory_mb"] = df["max_rss_kb"] / 1024
    df["method"] = method

    return df


df = pd.concat(
    [read_time_file(path, method) for method, path in FILES.items()],
    ignore_index=True,
)

summary = (
    df.groupby(["method", "dataset_size"], as_index=False)
      .agg(
          runtime_mean=("runtime_min", "mean"),
          runtime_sd=("runtime_min", "std"),
          memory_mean=("memory_mb", "mean"),
          memory_sd=("memory_mb", "std"),
          n=("runtime_min", "count"),
      )
)

summary[["runtime_sd", "memory_sd"]] = summary[["runtime_sd", "memory_sd"]].fillna(0)

methods = list(FILES.keys())
dataset_sizes = sorted(df["dataset_size"].unique())

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 10,
    "axes.linewidth": 1.0,
    "axes.labelsize": 11,
    "axes.titlesize": 12,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "legend.fontsize": 10,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

fig, axes = plt.subplots(2, 1, figsize=(7.2, 6.2), sharex=True)

x = np.arange(len(dataset_sizes))
bar_width = 0.24

plot_items = [
    ("runtime_mean", "runtime_sd", "Runtime (Min, log)"),
    ("memory_mean", "memory_sd", "Memory (MB, log)"),
]

for ax, (mean_col, sd_col, ylabel) in zip(axes, plot_items):
    for k, method in enumerate(methods):
        means = []
        sds = []

        for size in dataset_sizes:
            hit = summary[
                (summary["method"] == method) &
                (summary["dataset_size"] == size)
            ]

            if len(hit) == 0:
                means.append(np.nan)
                sds.append(0)
            else:
                means.append(hit[mean_col].iloc[0])
                sds.append(hit[sd_col].iloc[0])

        offset = (k - (len(methods) - 1) / 2) * bar_width

        ax.bar(
            x + offset,
            means,
            yerr=sds,
            width=bar_width,
            color=COLORS[method],
            label=method,
            edgecolor="black",
            linewidth=0.4,
            capsize=3,
            error_kw={
                "elinewidth": 0.8,
                "capthick": 0.8,
                "ecolor": "black",
            },
        )

    ax.set_ylabel(ylabel)
    ax.set_yscale("log")
    ax.grid(True, axis="y", which="major", color="#E6E6E6", linewidth=0.8)
    ax.grid(True, axis="y", which="minor", color="#F2F2F2", linewidth=0.5)
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

axes[0].set_title(SPECIES.replace("_", " "))
axes[0].legend(frameon=False, ncol=3, loc="best")

axes[1].set_xticks(x)
axes[1].set_xticklabels([str(v) for v in dataset_sizes], rotation=45, ha="right")
axes[1].set_xlabel("Dataset size")

plt.tight_layout()
plt.savefig(OUTPUT_PNG, dpi=600, bbox_inches="tight")
plt.savefig(OUTPUT_PDF, bbox_inches="tight")
plt.close()

print(f"Saved: {OUTPUT_PNG}")
print(f"Saved: {OUTPUT_PDF}")
