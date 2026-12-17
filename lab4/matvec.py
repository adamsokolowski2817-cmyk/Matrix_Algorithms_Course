import numpy as np


def matvec(node, x):
    x = np.asarray(x, dtype=float)

    # Sprawdzenie wymiarów
    if x.ndim != 1 or x.size != node.shape[1]:
        raise ValueError("Nieprawidłowy rozmiar wektora")

    # Przypadek 1: liść drzewa
    if node.children is None:

        # Liść zerowy
        if node.rank == 0:
            return np.zeros(node.shape[0])

        # Liść SVD: Hx = U(Vx)
        return node.U @ (node.V @ x)

    # Przypadek 2: węzeł wewnętrzny
    a, b, c, d = node.children

    # Podział wektora zgodny z podziałem macierzy
    mid = a.shape[1]
    x1 = x[:mid]
    x2 = x[mid:]

    # Rekurencyjne mnożenie bloków
    y1 = matvec(a, x1) + matvec(b, x2)
    y2 = matvec(c, x1) + matvec(d, x2)

    # Połączenie dwóch części wyniku
    return np.concatenate((y1, y2))
