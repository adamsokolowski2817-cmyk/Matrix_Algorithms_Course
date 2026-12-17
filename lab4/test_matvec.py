import numpy as np

from hmatrix_compression import create_tree
from matvec import matvec


# Ta sama macierz 8x8 co w Labie 3
A = np.zeros((8, 8))

A[:4, :4] = np.outer([1, 2, 3, 4], [1, 1, 1, 1])
A[:4, 4:] = 2
A[4:, :4] = 3
A[4:, 4:] = 4 * np.eye(4)

# Kompresja z Labu 3
tree = create_tree(A, r=1, delta=0.1)

# Wektor do wymnożenia
x = np.arange(1, 9, dtype=float)

# Mnożenie zwykłej macierzy
y_normal = A @ x

# Mnożenie bezpośrednio na drzewie
y_hierarchical = matvec(tree, x)

print("Wektor x:", x)
print("Wynik klasyczny:", y_normal)
print("Wynik hierarchiczny:", y_hierarchical)

error = np.linalg.norm(y_normal - y_hierarchical)

print("Błąd:", error)

np.testing.assert_allclose(
    y_hierarchical,
    y_normal,
    rtol=1e-10,
    atol=1e-10
)

print("TEST ZAKOŃCZONY POMYŚLNIE")
