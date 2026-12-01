"""Generate a synthetic figure for coordinate-specific oligo attribution.

Requires Matplotlib. Writes attribution.png and attribution.pdf beside this file.
The example uses 1-based inclusive coordinates, like the saved hit evidence.
"""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

ROOT = Path(__file__).resolve().parent
NAVY = "#23285A"
TEXT = "#3C4156"
MUTED = "#667085"
GRID = "#D5DAE3"
RED = "#B93818"
RED_LIGHT = "#FCE9E2"
WHITE = "#FFFFFF"

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "text.color": TEXT,
        "pdf.fonttype": 42,
    }
)


def coordinate_x(position):
    """Map a contig coordinate to a horizontal position in the figure."""
    return 1.48 + (position - 1) / 239 * 5.35


def rectangle(ax, x, y, width, height, color, border, linewidth=1.0):
    patch = Rectangle(
        (x, y), width, height, facecolor=color, edgecolor=border, linewidth=linewidth
    )
    ax.add_patch(patch)


def source_bar(ax, label, start, end, y, strand, color, flagged):
    x0 = coordinate_x(start)
    x1 = coordinate_x(end)
    ax.text(
        0.12, y + 0.19, label, fontsize=10, color=NAVY, fontweight="bold", va="center"
    )
    ax.text(0.12, y - 0.04, f"Strand {strand}", fontsize=8.5, color=MUTED, va="center")
    rectangle(
        ax,
        x0,
        y,
        x1 - x0,
        0.38,
        color,
        RED if flagged else NAVY,
        1.4 if flagged else 0.8,
    )
    ax.text(
        (x0 + x1) / 2,
        y + 0.19,
        f"{start}–{end}",
        ha="center",
        va="center",
        fontsize=9,
        color=NAVY,
    )


def source_map(ax, hit_start, hit_end, b_strand, flagged):
    ax.text(
        1.48, 2.28, "Contig coordinate map", fontsize=9.5, color=NAVY, fontweight="bold"
    )
    ax.text(6.83, 2.28, "Contig length: 240 bp", fontsize=8.5, color=MUTED, ha="right")
    ax.plot(
        [coordinate_x(1), coordinate_x(240)], [2.04, 2.04], color=NAVY, linewidth=1.2
    )
    for position in [1, 100, 180, 240]:
        x = coordinate_x(position)
        ax.plot([x, x], [1.99, 2.09], color=NAVY, linewidth=0.8)
        ax.text(x, 1.84, str(position), fontsize=8.5, ha="center", va="top", color=TEXT)
    source_bar(ax, "Oligo A", 1, 100, 1.24, "+", "#E8F0F6", "A" in flagged)
    source_bar(ax, "Oligo B", 81, 180, 0.69, b_strand, "#E5F2EF", "B" in flagged)
    source_bar(ax, "Oligo C", 161, 240, 0.14, "+", "#EEF0F5", "C" in flagged)
    x0 = coordinate_x(hit_start)
    x1 = coordinate_x(hit_end)
    ax.plot([x0, x0], [0.08, 1.76], color=RED, linewidth=1.2, linestyle="--")
    ax.plot([x1, x1], [0.08, 1.76], color=RED, linewidth=1.2, linestyle="--")
    ax.plot([x0, x1], [2.13, 2.13], color=RED, linewidth=3.0, solid_capstyle="butt")


def result_table(ax, flagged):
    ax.text(
        7.35,
        2.28,
        "Contig-derived evidence",
        fontsize=10,
        color=NAVY,
        fontweight="bold",
    )
    for y, oligo in [(1.24, "A"), (0.69, "B"), (0.14, "C")]:
        flagged_here = oligo in flagged
        color = RED if flagged_here else MUTED
        rectangle(
            ax, 7.35, y, 2.50, 0.38, RED_LIGHT if flagged_here else "#F5F6F8", color
        )
        ax.text(7.49, y + 0.19, f"Oligo {oligo}", fontsize=9.5, color=NAVY, va="center")
        ax.text(
            9.70,
            y + 0.19,
            "Flag" if flagged_here else "No attributed Flag",
            fontsize=9,
            color=color,
            fontweight="bold" if flagged_here else "normal",
            ha="right",
            va="center",
        )


def panel(ax, title, hit_start, hit_end, hit_label, b_strand, flagged, caption):
    ax.set_xlim(0, 10)
    ax.set_ylim(-0.65, 2.88)
    ax.axis("off")
    ax.text(0, 2.79, title, fontsize=12, color=NAVY, fontweight="bold", va="top")
    ax.text(
        0,
        2.39,
        f"Uncleared COMMEC hit: {hit_label}",
        fontsize=10,
        color=RED,
        fontweight="bold",
    )
    source_map(ax, hit_start, hit_end, b_strand, flagged)
    result_table(ax, flagged)
    ax.text(0, -0.22, caption, fontsize=9.3, color=TEXT, va="top")


def main():
    fig, axes = plt.subplots(3, 1, figsize=(12, 9.2))
    fig.suptitle(
        "Coordinate-specific attribution",
        fontsize=18,
        fontweight="bold",
        color=NAVY,
        y=0.985,
    )
    fig.text(
        0.5,
        0.951,
        "Only source oligos that intersect the final uncleared COMMEC hit inherit its concern.",
        ha="center",
        fontsize=11,
        color=TEXT,
    )
    panel(
        axes[0],
        "A. Localized hit: only the intersecting oligo inherits the Flag",
        111,
        150,
        "contig 111–150",
        "+",
        {"B"},
        "The hit intersects oligo B only. A and C belong to the contig but lie outside the concern region.",
    )
    panel(
        axes[1],
        "B. Hit in a shared overlap: both contributing oligos inherit the Flag",
        91,
        95,
        "contig 91–95",
        "+",
        {"A", "B"},
        "Contig bases 91–95 occur in both A and B. Oligo C does not intersect the hit.",
    )
    panel(
        axes[2],
        "C. Reverse-strand placement: return evidence in original oligo coordinates",
        111,
        150,
        "contig 111–150  →  oligo B 31–70",
        "−",
        {"B"},
        "Oligo B spans contig 81–180 on the reverse strand. Projection returns oligo B coordinates 31–70, not contig 111–150.",
    )
    fig.text(
        0.5,
        0.014,
        "Direct and contig-derived evidence combine with an OR rule. A direct Flag is preserved without a contig.",
        ha="center",
        fontsize=10.5,
        color=NAVY,
        fontweight="bold",
    )
    fig.tight_layout(rect=[0.02, 0.035, 0.985, 0.935], h_pad=1.6)
    fig.savefig(ROOT / "attribution.png", dpi=240, bbox_inches="tight", facecolor=WHITE)
    fig.savefig(ROOT / "attribution.pdf", bbox_inches="tight", facecolor=WHITE)
    print("Wrote attribution.png and attribution.pdf")


if __name__ == "__main__":
    main()
