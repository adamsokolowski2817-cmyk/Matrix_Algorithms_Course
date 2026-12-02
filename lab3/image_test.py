from pathlib import Path
from time import perf_counter

import numpy as np
from PIL import Image

from compression import create_tree, tree_stats


def reconstruct(node):
    if node.children is None:
        if node.rank == 0:
            return np.zeros(node.shape)
        return node.U @ node.V

    a, b, c, d = (reconstruct(child) for child in node.children)
    return np.block([[a, b], [c, d]])


image_path = Path(__file__).parent / "images" / "cinque-terre.jpg"
image = Image.open(image_path).convert("RGB")
image.thumbnail((500, 500))

V = np.asarray(
    image.convert("HSV").getchannel("V"),
    dtype=np.float64
) /255.0


Image.fromarray((V * 255).astype(np.uint8)).save("v_original.png")
print(f"{'r':<4} {'delta':<8} {'Czas [s]':<12} {'Błąd':<12} {'Liście':<10} {'Kompresja'}")

for r in [1, 4]:
    for delta in [0.25, 0.5, 1.0]:
        start = perf_counter()
        tree = create_tree(V, r, delta)
        elapsed = perf_counter() - start

        B = reconstruct(tree)
        stats = tree_stats(tree)

        error = np.linalg.norm(V - B) / np.linalg.norm(V)
        stored = stats["factor_values"] + stats["singular_values"]
        ratio = V.size / stored if stored else float("inf")

        print(
            f"{r:<4} {delta:<8} {elapsed:<12.4f} "
            f"{error:<12.4f} {stats['leaves']:<10} {ratio:.2f}x"
        )

        output = f"v_r{r}_delta{delta}.png"
        Image.fromarray(
            (np.clip(B, 0, 1) * 255).astype(np.uint8)
        ).save(output)
