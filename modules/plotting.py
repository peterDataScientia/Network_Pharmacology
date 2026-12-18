from __future__ import annotations

from io import BytesIO

import matplotlib.pyplot as plt
import textwrap
from modules.figure_style import axes, bubbles, rows, styled
from modules.hub_plots_v2 import consensus_centrality_figure, network_figure
import numpy as np
import pandas as pd

FIGSIZE = (6.66, 3.90)
EXPORT_DPI = 600


@styled
def figure_bytes(fig, fmt: str) -> bytes:
    buf = BytesIO()
    kwargs = {"format": fmt, "bbox_inches": "tight", "facecolor": "white"}
    if fmt.lower() == "png":
        kwargs["dpi"] = EXPORT_DPI
    fig.savefig(buf, **kwargs)
    buf.seek(0)
    return buf.getvalue()


@styled
def centrality_figure(hubs: pd.DataFrame, metric: str):
    data = hubs.sort_values(metric, ascending=True)
    fig, ax = plt.subplots(figsize=(7, max(4, .34 * len(data) + 1.5)), dpi=120)
    ax.barh(data["Gene"], data[metric], color="#006E9D")
    axes(ax, metric, integer=metric == "Degree")
    fig.tight_layout()
    return fig


@styled
def enrichment_figure(data: pd.DataFrame, title: str, top_n: int = 15):
    plot = data.copy()
    if not plot.empty:
        plot["fdr"] = pd.to_numeric(plot["fdr"], errors="coerce")
        plot["number_of_genes"] = pd.to_numeric(plot["number_of_genes"], errors="coerce").fillna(1)
        plot = plot.dropna(subset=["fdr"]).sort_values("fdr").head(top_n).copy()
    if plot.empty:
        fig, ax = plt.subplots(figsize=FIGSIZE, dpi=120)
        ax.text(0.5, 0.5, "No significant terms.", ha="center", va="center")
        ax.axis("off")
        return fig
    plot["score"] = -np.log10(plot["fdr"].clip(lower=1e-300))
    plot = plot.sort_values("score")
    labels = [textwrap.fill(str(s), 46) for s in plot["description"]]
    fig, ax, y = rows(labels, 11)
    sc = bubbles(ax, plot["score"], y, plot["number_of_genes"], plot["score"])
    axes(ax, "−log₁₀(FDR)")
    fig.suptitle(title, weight="bold", fontsize=15)
    fig.colorbar(sc, ax=ax, pad=0.03, aspect=32).set_label("−log₁₀(FDR)", weight="bold")
    fig.tight_layout()
    return fig
