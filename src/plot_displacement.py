"""Figure 1: how far each residue moves when IDE-C is held still
"""

import matplotlib.pyplot as plt
import numpy as np

from src.domain_coordinates import STATES, load_ide_chains, shared_residue_numbers
from src.domains import DOMAINS, LINKER
from src.download import PROJECT_ROOT
from src.rigid_body import REFERENCE, displacements

FIGURES_DIR = PROJECT_ROOT / "figures"


LINE_COLORS = {
    ("6B3Q", "B"): "#8c8c8c",
    ("6BF8", "A"): "#257de0",
    ("6BF8", "B"): "#f47230",
}
TEXT = "#191919"
MUTED_TEXT = "#666666"

# The residues in the R668 latch test (Mancl et al. 2026, Fig. 4C).
LATCH_RESIDUES = {309: "D309", 381: "E381", 668: "R668"}


def draw_regions(ax):
    """Shade the domains in alternating grays and name them above the plot."""
    regions = {"D1": DOMAINS["D1"], "D2": DOMAINS["D2"], "linker": LINKER}
    regions |= {"D3": DOMAINS["D3"], "D4": DOMAINS["D4"]}
    for index, (name, (first, last)) in enumerate(regions.items()):
        shade = "#f3f3f3" if index % 2 == 0 else "#ffffff"
        ax.axvspan(first - 0.5, last + 0.5, color=shade, linewidth=0, zorder=0)
        ax.text((first + last) / 2, 1.02, name, transform=ax.get_xaxis_transform(),
                ha="center", color=TEXT)


def mark_latch_residues(ax):
    for number, name in LATCH_RESIDUES.items():
        ax.axvline(number, color=MUTED_TEXT, linewidth=1.1, linestyle=(0, (5, 3)), zorder=1)
        ax.text(number + 5, 0.95, name, transform=ax.get_xaxis_transform(),
                va="top", color=MUTED_TEXT)


def draw_displacements(ax, chains, shared):
    first, last = DOMAINS["D1"][0], DOMAINS["D4"][1]
    numbers = np.arange(first, last + 1)
    for key, color in LINE_COLORS.items():
        moved = displacements(chains[REFERENCE], chains[key], shared)
        # Matplotlib breaks a line at NaN, so missing residues show as gaps.
        distances = [moved.get(number, np.nan) for number in numbers]
        label = f"{key[0]} chain {key[1]} ({STATES[key]})"
        ax.plot(numbers, distances, color=color, linewidth=1.5, label=label, zorder=2)
    ax.text(226, 43, "open subunit (O)", ha="right", color=TEXT)
    ax.text(100, 10.8, "partially open subunit (pO)", color=TEXT)
    ax.set_xlim(first, last)
    ax.set_ylim(bottom=0)


def main():
    chains = load_ide_chains()
    shared = shared_residue_numbers(chains)

    fig, ax = plt.subplots(figsize=(10, 4.8), layout="constrained")
    draw_regions(ax)
    mark_latch_residues(ax)
    draw_displacements(ax, chains, shared)

    ax.set_title("IDE-N swings away from IDE-C in the open subunit", loc="left", pad=26,
                 color=TEXT, fontweight="bold")
    ax.set_xlabel("Residue number", color=TEXT)
    ax.set_ylabel("Cα displacement after fitting IDE-C (Å)", color=TEXT)
    ax.tick_params(colors=MUTED_TEXT)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#c8c8c8")
    ax.grid(axis="y", color="#e2e2e2", linewidth=0.8)
    ax.set_axisbelow(True)
    ax.legend(title=f"Each compared with {REFERENCE[0]} chain {REFERENCE[1]} ({STATES[REFERENCE]})",
              loc="upper center", bbox_to_anchor=(0.5, -0.13), ncols=3, frameon=False)

    FIGURES_DIR.mkdir(exist_ok=True)
    path = FIGURES_DIR / "figure1_displacement.png"
    fig.savefig(path, dpi=200)
    print(f"Saved to {path.relative_to(PROJECT_ROOT)}")


if __name__ == "__main__":
    main()
