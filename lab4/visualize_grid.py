from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch

from grid3d import generate_grid_matrix
from hmatrix_compression import create_tree


def draw_tree(ax, node, row=0, col=0):
    n, m = node.shape

    # Liść - rysujemy jego obszar
    if node.children is None:
        zero = node.rank == 0

        rect = Rectangle(
            (col, row), m, n,
            facecolor="#f4f6f8" if zero else "#b8d9f0",
            edgecolor="#a4aab2" if zero else "#285e91",
            linewidth=0.4 if zero else 0.8 + 0.5 * node.rank
        )
        ax.add_patch(rect)
        return

    # Węzeł wewnętrzny - rysujemy czworo dzieci
    a, b, c, d = node.children

    mid_n = a.shape[0]
    mid_m = a.shape[1]

    draw_tree(ax, a, row, col)
    draw_tree(ax, b, row, col + mid_m)
    draw_tree(ax, c, row + mid_n, col)
    draw_tree(ax, d, row + mid_n, col + mid_m)


A = generate_grid_matrix(k=2)
tree = create_tree(A, r=1, delta=1e-8)
n = A.shape[0]

fig, axes = plt.subplots(1, 2, figsize=(11, 5))

# Oryginalna macierz rzadka
axes[0].spy(A, markersize=3, color="black")
axes[0].set_title("Macierz siatki 3D — 64×64")
axes[0].set_xlabel("Kolumna")
axes[0].set_ylabel("Wiersz")

# Podział hierarchiczny
draw_tree(axes[1], tree)
axes[1].set_xlim(0, n)
axes[1].set_ylim(n, 0)
axes[1].set_aspect("equal")
axes[1].set_title("Podział hierarchiczny")
axes[1].set_xlabel("Kolumna")
axes[1].set_ylabel("Wiersz")

axes[1].legend(
    handles=[
        Patch(facecolor="#b8d9f0", label="Liść rzędu 1"),
        Patch(facecolor="#f4f6f8", label="Liść zerowy")
    ],
    loc="upper right",
    fontsize=8
)

plt.tight_layout()

output = Path("wyniki_matvec")
output.mkdir(exist_ok=True)

plt.savefig(
    output / "04_macierz_i_hierarchia.png",
    dpi=250,
    bbox_inches="tight"
)
plt.close()

print("Zapisano wizualizację macierzy i hierarchii.")
