"""Figure 2: the distance from R668 to each latch partner, in every IDE chain.
"""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MultipleLocator

from src.domain_coordinates import STATES, load_ide_chains
from src.download import PROJECT_ROOT
from src.latch import CONTACT_CUTOFF, latch_distances
from src.plot_displacement import FIGURES_DIR, MUTED_TEXT, TEXT


PARTNER_STYLES = {309: ("R668–D309", "#008a17"), 381: ("R668–E381", "#6a4ce2")}
BAR_WIDTH = 0.16


def main():
    chains = load_ide_chains()
    measured = [latch_distances(residues) for residues in chains.values()]
    positions = np.arange(len(chains))

    fig, ax = plt.subplots(figsize=(7.5, 4.5), layout="constrained")
    for side, (partner, (label, color)) in zip((-1, 1), PARTNER_STYLES.items()):
        distances = [row[partner][0] if row[partner] else np.nan for row in measured]
        bars = ax.bar(positions + side * (BAR_WIDTH / 2 + 0.01), distances, BAR_WIDTH,
                      color=color, label=label, zorder=2)
        ax.bar_label(bars, fmt="%.1f", padding=2, color=TEXT, fontsize=8.5)

    ax.axhline(CONTACT_CUTOFF, color=MUTED_TEXT, linewidth=1.1, linestyle=(0, (5, 3)), zorder=3)
    ax.text(1.01, CONTACT_CUTOFF, f"{CONTACT_CUTOFF:g} Å contact\ncutoff", color=MUTED_TEXT,
            transform=ax.get_yaxis_transform(), va="center")

    ax.set_title("R668 touches neither D309 nor E381 in any chain", loc="left", pad=12,
                 color=TEXT, fontweight="bold")
    ax.set_xticks(positions, [f"{pdb_id} chain {chain_id}\n({STATES[pdb_id, chain_id]})"
                              for pdb_id, chain_id in chains])
    ax.set_ylabel("Shortest N–O distance (Å)", color=TEXT)
    ax.yaxis.set_major_locator(MultipleLocator(5))
    ax.tick_params(axis="y", colors=MUTED_TEXT)
    ax.tick_params(axis="x", length=0, labelcolor=TEXT)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#c8c8c8")
    ax.grid(axis="y", color="#e2e2e2", linewidth=0.8)
    ax.set_axisbelow(True)
    ax.legend(loc="upper left", frameon=False)

    FIGURES_DIR.mkdir(exist_ok=True)
    path = FIGURES_DIR / "figure2_latch.png"
    fig.savefig(path, dpi=200)
    print(f"Saved to {path.relative_to(PROJECT_ROOT)}")


if __name__ == "__main__":
    main()
