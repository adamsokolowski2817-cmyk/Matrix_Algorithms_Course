"""Wizualizacja drzewa H^2 — styl jak w visualize_grid.py."""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle

from grid3d import generate_grid_matrix
from hmatrix_arithmetic import h2_square
from hmatrix_compression import create_tree

R = 1
DELTA = 1e-8
K = 2
OUTPUT_DIR = Path(__file__).resolve().parent / "wyniki_h2"


def draw_tree(ax, node, row=0, col=0):
    n, m = node.shape

    if node.children is None:
        zero = node.rank == 0
        rect = Rectangle(
            (col, row),
            m,
            n,
            facecolor="#f4f6f8" if zero else "#b8d9f0",
            edgecolor="#a4aab2" if zero else "#285e91",
            linewidth=0.4 if zero else 0.8 + 0.5 * (node.rank or 0),
        )
        ax.add_patch(rect)
        return

    a, b, c, d = node.children
    mid_n = a.shape[0]
    mid_m = a.shape[1]

    draw_tree(ax, a, row, col)
    draw_tree(ax, b, row, col + mid_m)
    draw_tree(ax, c, row + mid_n, col)
    draw_tree(ax, d, row + mid_n, col + mid_m)


def main():
    OUTPUT_DIR.mkdir(exist_ok=True)
    A = generate_grid_matrix(k=K)
    H = create_tree(A, r=R, delta=DELTA)
    H2 = h2_square(H, R, DELTA)
    n = A.shape[0]

    fig, ax = plt.subplots(figsize=(6.5, 6))
    draw_tree(ax, H2)
    ax.set_xlim(0, n)
    ax.set_ylim(n, 0)
    ax.set_aspect("equal")
    ax.set_title(f"Podział hierarchiczny H² (k={K}, N={n})")
    ax.set_xlabel("Kolumna")
    ax.set_ylabel("Wiersz")
    ax.legend(
        handles=[
            Patch(facecolor="#b8d9f0", label="Liść skompresowany"),
            Patch(facecolor="#f4f6f8", label="Liść zerowy"),
        ],
        loc="upper right",
        fontsize=8,
    )
    plt.tight_layout()
    out = OUTPUT_DIR / f"h2_drzewo_k{K}.png"
    plt.savefig(out, dpi=250, bbox_inches="tight")
    plt.close()
    print(f"Zapisano {out}")


if __name__ == "__main__":
    main()