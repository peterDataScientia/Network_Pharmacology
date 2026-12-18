"""Presentation only. Keep Figentra settings local to figures and exports."""
from functools import wraps
from threading import RLock

import figentra
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.textpath import TextToPath
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator

_LOCK = RLock()
HUB = "#006E9D"
OTHER = "#96A9B9"


def styled(function):
    @wraps(function)
    def draw(*args, **kwargs):
        with _LOCK, mpl.rc_context():
            figentra.apply_style()
            mpl.rcParams.update({"pdf.fonttype": 42, "svg.fonttype": "none",
                                 "text.parse_math": False})
            return function(*args, **kwargs)
    return draw


def axes(ax, label, integer=False):
    ax.xaxis.set_major_locator(MaxNLocator(nbins=5, integer=integer))
    figentra.style_axes(ax, xlabel=label)


def key(ax, entries):
    handles = [Patch(color=color, label=name) for name, color in entries]
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0, 1.015),
              borderaxespad=0, ncol=len(handles), frameon=False,
              handlelength=1, columnspacing=1.2, prop={"weight": "bold", "size": 11})


def rows(labels, width=6):
    # Reserve space per wrapped line. Place every term at a unique coordinate,
    # even if two databases use the same description.
    sizes = [0.36 + 0.22 * s.count("\n") for s in labels]
    points, total = [], 0
    for size in sizes:
        points.append(total + size / 2)
        total += size
    measure = TextToPath()
    font = FontProperties(family="DejaVu Sans", weight="bold", size=12)
    longest = max(measure.get_text_width_height_descent(line, font, False)[0]
                  for label in labels for line in label.split("\n")) / 72
    width += max(0, longest - 5.6)
    fig, ax = plt.subplots(figsize=(width, max(3.9, total + 1.7)), dpi=120)
    ax.set_yticks(points, labels)
    ax.set_ylim(-0.08, total + 0.08)
    ax.tick_params(axis="y", pad=7)
    return fig, ax, points


def bubbles(ax, x, y, counts, colour):
    ceiling = max(float(counts.max()), 1)
    def area(c):
        return 320 * c / ceiling

    sc = ax.scatter(x, y, s=area(counts), c=colour, cmap="viridis",
                    linewidths=0.65, edgecolors="#203747")
    values = sorted(set(counts))
    sample = sorted({values[0], values[len(values) // 2], values[-1]})
    handles = [Line2D([], [], linestyle="none", marker="o", color="#38566B",
                      markersize=area(v)**0.5, label=f"{v:g}") for v in sample]
    ax.legend(handles=handles, title="Gene count", loc="lower left",
              title_fontproperties={"size": 11, "weight": "bold"},
              prop={"size": 11, "weight": "bold"}, frameon=False,
              ncol=len(sample), bbox_to_anchor=(0, 1.01), borderaxespad=0)
    ax.margins(x=0.08)
    return sc
