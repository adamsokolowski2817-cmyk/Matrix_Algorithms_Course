from dataclasses import dataclass
import numpy as np
from scipy.sparse.linalg import svds
from scipy import sparse


@dataclass
class Node:
    shape: tuple[int, int]
    rank: int | None = None
    U: np.ndarray | None = None
    V: np.ndarray | None = None
    singular_values: np.ndarray | None = None
    children: tuple["Node", ...] | None = None



def truncated_svd(A, k):
    if min(A.shape) <= 32 or k == min(A.shape):
        
        dense = A.toarray() if sparse.issparse(A) else A

        U, s, Vt = np.linalg.svd(dense, full_matrices=False)
        return U[:, :k], s[:k], Vt[:k, :]

    U, s, Vt = svds(A, k=k, which="LM", rng=0)

    order = np.argsort(s)[::-1]
    return U[:, order], s[order], Vt[order, :]



def compress_matrix(shape, U, s, Vt, r, delta):
    rank = int(np.count_nonzero(s[:r] >= delta))

    if rank == 0:
        return Node(shape, rank=0)

    return Node(
        shape=shape,
        rank=rank,
        U=U[:, :rank].copy(),
        V=s[:rank, None] * Vt[:rank, :],
        singular_values=s[:rank].copy()
    )


def create_tree(A, r, delta):
    # Obsługa macierzy rzadkich i gęstych
    if sparse.issparse(A):
        A = A.tocsr().astype(float, copy=False)
    else:
        A = np.asarray(A, dtype=float)

    if A.ndim != 2 or 0 in A.shape:
        raise ValueError("A musi być niepustą macierzą 2D")

    if r < 1 or delta <= 0:
        raise ValueError("Wymagane: r >= 1 oraz delta > 0")

    # Wykrywanie bloku zerowego
    if sparse.issparse(A):
        is_zero = A.nnz == 0
    else:
        is_zero = not np.any(A)

    if is_zero:
        return Node(A.shape, rank=0)

    # Częściowy rozkład SVD
    k = min(r + 1, min(A.shape))
    U, s, Vt = truncated_svd(A, k)

    # Warunek kompresji
    if k <= r or s[r] < delta:
        return compress_matrix(A.shape, U, s, Vt, r, delta)

    # Podział na cztery bloki
    n, m = A.shape
    mid_n = n // 2
    mid_m = m // 2

    children = (
        create_tree(A[:mid_n, :mid_m], r, delta),
        create_tree(A[:mid_n, mid_m:], r, delta),
        create_tree(A[mid_n:, :mid_m], r, delta),
        create_tree(A[mid_n:, mid_m:], r, delta)
    )

    return Node(A.shape, children=children)


def tree_stats(tree):
    stats = {
        "nodes": 0,
        "leaves": 0,
        "zero_leaves": 0,
        "factor_values": 0,
        "singular_values": 0,
        "ranks": {}
    }

    def visit(node):
        stats["nodes"] += 1

        if node.children is not None:
            for child in node.children:
                visit(child)
            return

        stats["leaves"] += 1
        rank = node.rank
        stats["ranks"][rank] = stats["ranks"].get(rank, 0) + 1

        if rank == 0:
            stats["zero_leaves"] += 1
        else:
            stats["factor_values"] += node.U.size + node.V.size
            stats["singular_values"] += node.singular_values.size

    visit(tree)
    return stats
