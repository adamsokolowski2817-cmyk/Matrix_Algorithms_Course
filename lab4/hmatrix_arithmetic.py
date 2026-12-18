"""Arytmetyka macierzy hierarchicznych: dodawanie, mnożenie i rekompresja."""

from __future__ import annotations

import numpy as np

from hmatrix_compression import Node, compress_matrix, create_tree
from reconstruction import reconstruct

# Poniżej tego rozmiaru blok mnożymy gęsto (mały koszt, brak głębokiej rekurencji).
_MIN_DENSE = 48


def _is_leaf(node: Node) -> bool:
    return node.children is None


def _zero_leaf(shape: tuple[int, int]) -> Node:
    return Node(shape, rank=0)


def singular_values_from_factors(U: np.ndarray, V: np.ndarray) -> np.ndarray:
    """Wartości osobliwe bloku U @ V (QR + SVD małego R @ V)."""
    if U.size == 0 or V.size == 0 or U.shape[1] == 0:
        return np.array([], dtype=float)

    Q, R = np.linalg.qr(U, mode="reduced")
    W = R @ V
    return np.linalg.svd(W, compute_uv=False)


def split_leaf(node: Node) -> Node:
    """Dzieli liść na cztery dzieci bez budowania gęstego bloku."""
    if not _is_leaf(node):
        raise ValueError("split_leaf wymaga liścia")

    n, m = node.shape
    mid_n = n // 2
    mid_m = m // 2

    shapes = (
        (mid_n, mid_m),
        (mid_n, m - mid_m),
        (n - mid_n, mid_m),
        (n - mid_n, m - mid_m),
    )

    if node.rank == 0:
        children = tuple(_zero_leaf(shape) for shape in shapes)
        return Node(node.shape, children=children)

    U, V = node.U, node.V
    slices = (
        (slice(None, mid_n), slice(None, mid_m)),
        (slice(None, mid_n), slice(mid_m, None)),
        (slice(mid_n, None), slice(None, mid_m)),
        (slice(mid_n, None), slice(mid_m, None)),
    )

    children = []
    for shape, (rs, cs) in zip(shapes, slices):
        U_c = U[rs, :]
        V_c = V[:, cs]
        sv = singular_values_from_factors(U_c, V_c)
        rank = node.rank
        if sv.size < rank:
            sv = np.pad(sv, (0, rank - sv.size))
        else:
            sv = sv[:rank].copy()
        children.append(
            Node(shape, rank=rank, U=U_c, V=V_c, singular_values=sv)
        )

    return Node(node.shape, children=tuple(children))


def recompress_uv(
    U: np.ndarray,
    V: np.ndarray,
    r: int,
    delta: float,
    shape: tuple[int, int] | None = None,
) -> Node:
    """QR(U) + SVD(R @ V); bez macierzy gęstej rozmiaru bloku."""
    if shape is None:
        shape = (U.shape[0], V.shape[1])

    m, p = U.shape
    p2, n = V.shape
    if p != p2:
        raise ValueError("Niezgodny rząd czynników U i V")

    if p == 0 or m == 0 or n == 0:
        return _zero_leaf(shape)

    Q, R = np.linalg.qr(U, mode="reduced")
    W = R @ V

    U_w, s, Vt = np.linalg.svd(W, full_matrices=False)
    if s.size == 0:
        return _zero_leaf(shape)

    U_full = Q @ U_w
    return compress_matrix(shape, U_full, s, Vt, r, delta)


def recompress_node(node: Node, r: int, delta: float) -> Node:
    """Rekurencyjnie stosuje limity r i delta (nowe węzły, bez aliasów)."""
    if _is_leaf(node):
        if node.rank == 0:
            return _zero_leaf(node.shape)
        return recompress_uv(node.U, node.V, r, delta, node.shape)

    children = tuple(recompress_node(child, r, delta) for child in node.children)
    return Node(node.shape, children=children)


def add_nodes(A: Node, B: Node, r: int, delta: float) -> Node:
    """Suma dwóch macierzy hierarchicznych o tym samym kształcie."""
    if A.shape != B.shape:
        raise ValueError("Dodawanie wymaga zgodnych wymiarów bloków")

    if _is_leaf(A) and A.rank == 0:
        return recompress_node(B, r, delta)
    if _is_leaf(B) and B.rank == 0:
        return recompress_node(A, r, delta)

    if not _is_leaf(A) and not _is_leaf(B):
        children = tuple(
            add_nodes(a, b, r, delta) for a, b in zip(A.children, B.children)
        )
        return Node(A.shape, children=children)

    if _is_leaf(A) and not _is_leaf(B):
        return add_nodes(split_leaf(A), B, r, delta)
    if not _is_leaf(A) and _is_leaf(B):
        return add_nodes(A, split_leaf(B), r, delta)

    # Oba liście SVD
    U = np.hstack((A.U, B.U))
    V = np.vstack((A.V, B.V))
    return recompress_uv(U, V, r, delta, A.shape)


def multiply_nodes(A: Node, B: Node, r: int, delta: float) -> Node:
    """Iloczyn dwóch macierzy hierarchicznych."""
    if A.shape[1] != B.shape[0]:
        raise ValueError("Niezgodny wymiar wewnętrzny mnożenia")

    out_shape = (A.shape[0], B.shape[1])

    if _is_leaf(A) and A.rank == 0:
        return _zero_leaf(out_shape)
    if _is_leaf(B) and B.rank == 0:
        return _zero_leaf(out_shape)

    if not _is_leaf(A) and not _is_leaf(B):
        n, k, m = A.shape[0], A.shape[1], B.shape[1]
        if max(n, k, m) <= _MIN_DENSE:
            return create_tree(reconstruct(A) @ reconstruct(B), r, delta)

        a11, a12, a21, a22 = A.children
        b11, b12, b21, b22 = B.children
        c11 = add_nodes(
            multiply_nodes(a11, b11, r, delta),
            multiply_nodes(a12, b21, r, delta),
            r,
            delta,
        )
        c12 = add_nodes(
            multiply_nodes(a11, b12, r, delta),
            multiply_nodes(a12, b22, r, delta),
            r,
            delta,
        )
        c21 = add_nodes(
            multiply_nodes(a21, b11, r, delta),
            multiply_nodes(a22, b21, r, delta),
            r,
            delta,
        )
        c22 = add_nodes(
            multiply_nodes(a21, b12, r, delta),
            multiply_nodes(a22, b22, r, delta),
            r,
            delta,
        )
        return Node(out_shape, children=(c11, c12, c21, c22))

    if not _is_leaf(A) and _is_leaf(B):
        return multiply_nodes(A, split_leaf(B), r, delta)
    if _is_leaf(A) and not _is_leaf(B):
        return multiply_nodes(split_leaf(A), B, r, delta)

    middle = A.V @ B.U
    U_prod = A.U @ middle
    return recompress_uv(U_prod, B.V, r, delta, out_shape)


def h2_square(H: Node, r: int, delta: float) -> Node:
    """H^2 = multiply_nodes(H, H)."""
    return multiply_nodes(H, H, r, delta)