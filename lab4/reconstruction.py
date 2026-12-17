"""Rekonstrukcja z Labu 3, do weryfikacji wynikow w Labie 4."""
import numpy as np


def reconstruct(node):
    if node.children is None:
        if node.rank == 0:
            return np.zeros(node.shape)
        return node.U @ node.V

    a, b, c, d = (reconstruct(child) for child in node.children)
    return np.block([[a, b], [c, d]])
