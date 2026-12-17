import numpy as np

from grid3d import generate_grid_matrix
from hmatrix_compression import create_tree, tree_stats
from matvec import matvec


# Siatka 4x4x4 = macierz 64x64
A_sparse = generate_grid_matrix(k=2)
A = A_sparse.toarray()

# Kompresja za pomocą kodu z Labu 3
tree = create_tree(A, r=1, delta=1e-8)

# Wektor testowy
x = np.arange(1, A.shape[1] + 1, dtype=float)

# Mnożenie klasyczne i hierarchiczne
y_normal = A @ x
y_hierarchical = matvec(tree, x)

error = np.linalg.norm(y_normal - y_hierarchical)

print("Rozmiar macierzy:", A.shape)
print("Elementy niezerowe:", A_sparse.nnz)
print("Liczba wezlow:", tree_stats(tree)["nodes"])
print("Blad mnozenia:", error)

np.testing.assert_allclose(
    y_hierarchical,
    y_normal,
    rtol=1e-8,
    atol=1e-8
)

print("TEST SIATKI 3D ZAKONCZONY POMYSLNIE")
