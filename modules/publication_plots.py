from __future__ import annotations

from modules.figure_style import axes, bubbles, key, rows, styled
from matplotlib.ticker import MaxNLocator
import math
import textwrap

import matplotlib.pyplot as plt
import pandas as pd


CATEGORY_SPECS = [
    ("go_mf_reduced", "GO-MF"),
    ("go_cc_reduced", "GO-CC"),
    ("go_bp_reduced", "GO-BP"),
    ("reactome_reduced", "Reactome"),
]

CATEGORY_COLORS = {
    "GO-MF": "#8C6BB1",
    "GO-CC": "#41AB5D",
    "GO-BP": "#2B8CBE",
    "Reactome": "#E34A33",
}


def _gene_ratio(value) -> float:
    text = str(value or "").strip()
    if "/" in text:
        left, right = text.split("/", 1)
        try:
            numerator = float(left)
            denominator = float(right)
            return numerator / denominator if denominator else 0.0
        except ValueError:
            return 0.0
    try:
        return float(text)
    except ValueError:
        return 0.0


def prepare_publication_figure_data(
    reduced_tables: dict[str, pd.DataFrame],
    *,
    categories: list[str] | None = None,
    top_n_by_category: dict[str, int] | None = None,
    sort_by: str = "Adjusted P-value",
    display_cutoff: float | None = None,
    selected_term_ids: dict[str, list[str]] | None = None,
    wrap_width: int = 48,
) -> pd.DataFrame:
    categories = categories or [label for _, label in CATEGORY_SPECS]
    top_n_by_category = top_n_by_category or {}
    selected_term_ids = selected_term_ids or {}
    frames: list[pd.DataFrame] = []

    for key, category in CATEGORY_SPECS:
        if category not in categories:
            continue
        df = reduced_tables.get(key, pd.DataFrame()).copy()
        if df.empty or "p.adjust" not in df.columns or "Count" not in df.columns:
            continue

        df["p.adjust"] = pd.to_numeric(df["p.adjust"], errors="coerce")
        df["Count"] = pd.to_numeric(df["Count"], errors="coerce")
        df = df.dropna(subset=["p.adjust", "Count"])
        df = df[df["p.adjust"] > 0]
        if display_cutoff is not None:
            df = df[df["p.adjust"] < float(display_cutoff)]

        ids = [str(x) for x in selected_term_ids.get(category, []) if str(x)]
        if ids and "ID" in df.columns:
            df = df[df["ID"].astype(str).isin(ids)]

        if df.empty:
            continue

        df["GeneRatioValue"] = (
            df["GeneRatio"].map(_gene_ratio)
            if "GeneRatio" in df.columns
            else 0.0
        )
        if sort_by == "Gene count":
            df = df.sort_values(
                ["Count", "p.adjust"],
                ascending=[False, True],
            )
        elif sort_by == "Gene ratio":
            df = df.sort_values(
                ["GeneRatioValue", "p.adjust"],
                ascending=[False, True],
            )
        else:
            df = df.sort_values(
                ["p.adjust", "Count"],
                ascending=[True, False],
            )

        if not ids:
            limit = int(top_n_by_category.get(category, 10))
            df = df.head(max(1, limit))

        df["Category"] = category
        raw_labels = df.get("Description", df.get("ID", "")).astype(str)
        df["Label"] = raw_labels.map(
            lambda value: textwrap.fill(value, width=max(20, int(wrap_width)))
        )
        frames.append(df)

    if not frames:
        return pd.DataFrame()

    data = pd.concat(frames, ignore_index=True)
    data["Significance"] = -data["p.adjust"].map(math.log10)
    order = {"GO-MF": 0, "GO-CC": 1, "GO-BP": 2, "Reactome": 3}
    data["_cat"] = data["Category"].map(order)
    return data


def _empty_figure(message: str = "No reduced enrichment terms available."):
    fig, ax = plt.subplots(figsize=(8, 4), dpi=150)
    ax.text(0.5, 0.5, message, ha="center", va="center")
    ax.axis("off")
    return fig


SCORE = "−log₁₀(adjusted P-value)"


def _category_key(ax, data):
    key(ax, [(c, colour) for c, colour in CATEGORY_COLORS.items()
             if c in set(data["Category"])])


@styled
def mirrored_enrichment_figure(
    reduced_tables: dict[str, pd.DataFrame],
    top_n_per_category: int = 10,
    *,
    categories: list[str] | None = None,
    top_n_by_category: dict[str, int] | None = None,
    sort_by: str = "Adjusted P-value",
    display_cutoff: float | None = None,
    selected_term_ids: dict[str, list[str]] | None = None,
    wrap_width: int = 48,
):
    if top_n_by_category is None:
        top_n_by_category = {
            label: int(top_n_per_category)
            for _, label in CATEGORY_SPECS
        }

    data = prepare_publication_figure_data(
        reduced_tables,
        categories=categories,
        top_n_by_category=top_n_by_category,
        sort_by=sort_by,
        display_cutoff=display_cutoff,
        selected_term_ids=selected_term_ids,
        wrap_width=wrap_width,
    )
    if data.empty:
        return _empty_figure()

    data = data.sort_values(
        ["_cat", "p.adjust", "Count"],
        ascending=[True, True, False],
    )
    data = data.iloc[::-1].reset_index(drop=True)

    fig, left, y = rows(data["Label"], 13)
    # Match the two physical plot heights without mixing their units.
    width, height = fig.get_size_inches()
    split = 1 - 3.55 / width
    left.set_position([split - 3.25 / width, .95 / height, 3.25 / width, 1 - 1.71 / height])
    right = fig.add_axes([split, .95 / height, 3 / width, 1 - 1.71 / height])
    right.set_ylim(left.get_ylim())
    right.set_yticks([])
    left.barh(y, data["Significance"], height=.23, color=data["Category"].map(CATEGORY_COLORS))
    right.barh(y, data["Count"], height=.23, color="#344F64")
    left.set_xlim(max(1, data["Significance"].max()) * 1.07, 0)
    maximum = max(1, data["Count"].max())
    right.set_xlim(0, maximum * 1.23)
    for pos, count in zip(y, data["Count"]):
        right.text(count + maximum * .025, pos, f"{count:g}", va="center",
                   fontsize=11, weight="bold", color="#203747")
    axes(left, SCORE)
    axes(right, "Gene count", integer=True)
    right.xaxis.set_major_locator(MaxNLocator(nbins=4, integer=True, prune="lower"))
    left.spines["left"].set_visible(False)
    left.tick_params(axis="y", length=0)
    _category_key(left, data)
    return fig


@styled
def horizontal_bar_enrichment_figure(reduced_tables, **kwargs):
    data = prepare_publication_figure_data(reduced_tables, **kwargs)
    if data.empty:
        return _empty_figure()
    data = data.sort_values(["_cat", "p.adjust", "Count"], ascending=[True, True, False]).iloc[::-1]
    fig, ax, y = rows(data["Label"], 11.8)
    ax.barh(y, data["Significance"], height=.24, color=data["Category"].map(CATEGORY_COLORS))
    axes(ax, SCORE)
    _category_key(ax, data)
    fig.tight_layout()
    return fig


@styled
def dot_enrichment_figure(reduced_tables, **kwargs):
    data = prepare_publication_figure_data(reduced_tables, **kwargs)
    if data.empty:
        return _empty_figure()
    data = data.sort_values(["_cat", "p.adjust", "Count"], ascending=[True, True, False]).iloc[::-1]
    labels = [f"{cat}  ·  {term}" for cat, term in zip(data["Category"], data["Label"])]
    fig, ax, y = rows(labels, 13)
    sc = bubbles(ax, data["GeneRatioValue"], y, data["Count"], data["Significance"])
    axes(ax, "Gene ratio")
    cbar = fig.colorbar(sc, ax=ax, pad=.03, aspect=25, shrink=.92)
    cbar.set_label(SCORE, fontsize=13, weight="bold")
    fig.tight_layout()
    return fig


def publication_enrichment_figure(
    reduced_tables: dict[str, pd.DataFrame],
    *,
    plot_type: str = "Mirrored",
    categories: list[str] | None = None,
    top_n_by_category: dict[str, int] | None = None,
    sort_by: str = "Adjusted P-value",
    display_cutoff: float | None = None,
    selected_term_ids: dict[str, list[str]] | None = None,
    wrap_width: int = 48,
):
    kwargs = {
        "categories": categories,
        "top_n_by_category": top_n_by_category,
        "sort_by": sort_by,
        "display_cutoff": display_cutoff,
        "selected_term_ids": selected_term_ids,
        "wrap_width": wrap_width,
    }
    if plot_type == "Dot plot":
        return dot_enrichment_figure(reduced_tables, **kwargs)
    if plot_type == "Horizontal bar":
        return horizontal_bar_enrichment_figure(reduced_tables, **kwargs)
    return mirrored_enrichment_figure(reduced_tables, **kwargs)
