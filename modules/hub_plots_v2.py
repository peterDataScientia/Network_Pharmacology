from __future__ import annotations

import math
from matplotlib.patches import Patch
from modules.figure_style import HUB, OTHER, axes as style_metric, key, styled
import matplotlib.pyplot as plt
import networkx as nx
import pandas as pd

FIGSIZE = (6.66, 3.90)


def _label_nodes(ax, graph, pos, sizes, font, centered, hubs, hub_color, other_color):
    # Work in display points so node diameters and text extents share units.
    ax.figure.canvas.draw()
    renderer = ax.figure.canvas.get_renderer()
    scale = 72 / ax.figure.dpi
    nodes = list(graph)
    coords = ax.transData.transform([pos[n] for n in nodes]) * scale
    radii = [math.sqrt(size) / 2 for size in sizes]
    obstacles = [(x-r, y-r, x+r, y+r) for (x, y), r in zip(coords, radii)]
    used = []
    for i in sorted(range(len(nodes)), key=lambda i: (nodes[i] not in hubs, -sizes[i])):
        node = nodes[i]
        x, y = coords[i]
        t = ax.annotate(str(node), pos[node], xytext=(0, 0), textcoords="offset points",
                        ha="center", va="center", fontsize=font, weight="bold",
                        bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=.94),
                        zorder=6)
        extent = t.get_window_extent(renderer)
        w, h = extent.width * scale / 2 + 3, extent.height * scale / 2 + 3
        directions = [(0,-1),(0,1),(1,0),(-1,0),(1,1),(-1,1),(1,-1),(-1,-1)]
        offsets = [(0, 0)] if centered else []
        offsets += [(a*(radii[i]+w+pad), b*(radii[i]+h+pad))
                    for pad in (1, 13, 26, 40) for a,b in directions]
        best = math.inf
        for dx, dy in offsets:
            box = (x+dx-w, y+dy-h, x+dx+w, y+dy+h)
            collision = 0
            for j, (l, b, r, top) in enumerate(obstacles + used):
                if j == i:
                    continue
                if box[0] < r and box[2] > l and box[1] < top and box[3] > b:
                    collision += 10 if j >= len(nodes) else 1
            if collision < best:
                best, chosen, footprint = collision, (dx, dy), box
            if best == 0:
                break
        used.append(footprint)
        t.set_position(chosen)
        if chosen == (0, 0):
            t.get_bbox_patch().set_facecolor(hub_color if node in hubs else other_color)
            t.set_color("white" if node in hubs else "#172C40")
        else:
            ax.annotate("", pos[node], xytext=chosen, textcoords="offset points",
                        arrowprops=dict(arrowstyle="-", color="#38566B", lw=.95, shrinkB=radii[i]), zorder=3)


@styled
def network_figure(
    graph: nx.Graph,
    hubs: set[str] | None = None,
    *,
    layout: str = "force_directed",
    show_labels: bool = True,
    label_font_size: int | None = None,
    colorblind_friendly: bool = True,
    center_node_labels: bool = False,
    show_regulatory_signs: bool = True,
):
    hubs = hubs or set()
    side = min(18, max(7.5, math.sqrt(len(graph)) * 1.4))
    fig, ax = plt.subplots(figsize=(side*1.1, side), dpi=120)
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")

    if graph.number_of_nodes() == 0:
        ax.text(
            0.5,
            0.5,
            "No interactions passed the selected settings.",
            ha="center",
            va="center",
        )
        ax.axis("off")
        return fig

    if layout == "circular":
        pos = nx.circular_layout(graph)
    else:
        pos = nx.spring_layout(graph, seed=42, weight=None)

    degree = dict(graph.degree())
    sizes = [90 + 30 * degree[n] for n in graph.nodes]

    if colorblind_friendly:
        hub_color = HUB
        other_color = OTHER
        edge_color = "#5F6368"
    else:
        hub_color = "#2E9B4D"
        other_color = "#4D7FB8"
        edge_color = "#7C8793"

    node_colors = [hub_color if n in hubs else other_color for n in graph.nodes]
    widths = [
        0.55 + 1.6 * float(graph[u][v].get("string_confidence", 0.0) or 0.0)
        for u, v in graph.edges
    ]

    nx.draw_networkx_edges(
        graph,
        pos,
        width=widths,
        node_size=sizes,
        alpha=0.29,
        edge_color=edge_color,
        arrows=graph.is_directed(),
        arrowsize=12 if graph.is_directed() else 10,
        connectionstyle="arc3,rad=0.05" if graph.is_directed() else "arc3",
        ax=ax,
    )
    nx.draw_networkx_nodes(
        graph,
        pos,
        node_size=sizes,
        node_color=node_colors,
        edgecolors="white",
        linewidths=0.7,
        alpha=0.95,
        ax=ax,
    )

    if graph.is_directed() and show_regulatory_signs:
        edge_labels = {}
        for u, v, attrs in graph.edges(data=True):
            sign = str(attrs.get("sign", "")).strip().lower()
            if sign == "pos":
                edge_labels[(u, v)] = "+"
            elif sign == "neg":
                edge_labels[(u, v)] = "−"
        if edge_labels:
            nx.draw_networkx_edge_labels(
                graph,
                pos,
                edge_labels=edge_labels,
                font_size=8,
                rotate=False,
                label_pos=0.55,
                bbox={"alpha": 0.0, "edgecolor": "none"},
                ax=ax,
            )

    ax.margins(.17)
    ax.set_aspect("equal", adjustable="box")
    ax.axis("off")
    fig.subplots_adjust(left=.04, right=.96, bottom=.04, top=.9)
    key(ax, [("4/4 consensus hub", hub_color), ("Other target", other_color)])
    if show_labels:
        font = 12 if label_font_size is None else max(5, min(int(label_font_size), 50))
        _label_nodes(ax, graph, pos, sizes, font, center_node_labels, hubs, hub_color, other_color)
    return fig


@styled
def consensus_centrality_figure(ranked: pd.DataFrame, top_n: int):
    metrics = ["Degree", "Betweenness", "Closeness", "Eigenvector"]
    fig, axes = plt.subplots(2, 2, figsize=(10, max(6.6, 2.6 + .51 * min(top_n, len(ranked)))), dpi=120)
    axes = axes.ravel()

    if ranked.empty:
        for ax in axes:
            ax.axis("off")
        axes[0].text(0.5, 0.5, "No connected PPI nodes.", ha="center", va="center")
        fig.tight_layout()
        return fig

    consensus = set(
        ranked.loc[ranked["4/4 consensus hub"], "Gene"].astype(str)
        if "4/4 consensus hub" in ranked.columns
        else []
    )

    for idx, (ax, metric) in enumerate(zip(axes, metrics)):
        data = (
            ranked.sort_values(
                [metric, "Degree", "Gene"],
                ascending=[False, False, True],
            )
            .head(min(top_n, len(ranked)))
            .sort_values(metric, ascending=True)
        )
        colors = [HUB if gene in consensus else OTHER for gene in data["Gene"]]
        ax.barh(data["Gene"], data[metric], color=colors, height=.72)
        style_metric(ax, metric, integer=metric == "Degree")
        ax.text(0, 1.035, chr(65 + idx), transform=ax.transAxes,
                ha="left", va="bottom", fontsize=15, weight="bold")
    fig.legend(handles=[Patch(color=HUB, label="4/4 consensus hub"),
                        Patch(color=OTHER, label="Other target")],
               loc="upper center", ncol=2, frameon=False,
               prop={"weight": "bold", "size": 11})
    fig.tight_layout(rect=[0, 0, 1, 1 - .48 / fig.get_figheight()], h_pad=2, w_pad=2)
    return fig
