import numpy as np
from time import perf_counter

from grid3d import generate_grid_matrix
from hmatrix_compression import create_tree, tree_stats
from matvec import matvec

for k in [2, 3]:
    A = generate_grid_matrix(k)

    start = perf_counter()
    tree = create_tree(A, r=1, delta=1e-8)
    elapsed = perf_counter() - start

    x = np.arange(1, A.shape[1] + 1, dtype=float)

    y_normal = A @ x
    y_hierarchical = matvec(tree, x)

    error = np.linalg.norm(y_normal - y_hierarchical)
    stats = tree_stats(tree)

    print(f"\nk = {k}")
    print("Rozmiar:", A.shape)
    print("Elementy niezerowe:", A.nnz)
    print("Wezly drzewa:", stats["nodes"])
    print(f"Czas kompresji: {elapsed:.4f} s")
    print(f"Blad mnozenia: {error:.3e}")

    np.testing.assert_allclose(
        y_hierarchical,
        y_normal,
        rtol=1e-8,
        atol=1e-8
    )

    print("TEST PASSED")
