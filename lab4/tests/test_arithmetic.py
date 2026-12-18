import numpy as np

from hmatrix_arithmetic import (
    add_nodes,
    h2_square,
    multiply_nodes,
    recompress_node,
    recompress_uv,
    singular_values_from_factors,
    split_leaf,
)
from hmatrix_compression import create_tree, tree_stats
from matvec import matvec
from reconstruction import reconstruct


R = 2
DELTA = 1e-8


def test_add_zero_leaves():
    shape = (8, 8)
    z = create_tree(np.zeros(shape), r=1, delta=DELTA)
    out = add_nodes(z, z, R, DELTA)
    assert out.rank == 0
    np.testing.assert_allclose(reconstruct(out), 0.0)


def test_add_zero_and_svd_leaf():
    A = np.outer(np.arange(1.0, 9.0), np.arange(1.0, 9.0))
    H = create_tree(A, r=1, delta=1e-10)
    Z = create_tree(np.zeros((8, 8)), r=1, delta=DELTA)
    out = add_nodes(H, Z, R, DELTA)
    np.testing.assert_allclose(reconstruct(out), A, atol=1e-8)


def test_add_two_svd_leaves():
    x = np.arange(1.0, 17.0)
    y = np.arange(1.0, 17.0)
    A = np.outer(x, y)
    B = np.outer(y, x)
    Ha = create_tree(A, r=1, delta=1e-10)
    Hb = create_tree(B, r=1, delta=1e-10)
    out = add_nodes(Ha, Hb, R, DELTA)
    np.testing.assert_allclose(reconstruct(out), A + B, atol=1e-7)


def test_add_internal_nodes():
    A = np.eye(8)
    B = np.flipud(np.eye(8))
    Ha = create_tree(A, r=1, delta=0.5)
    Hb = create_tree(B, r=1, delta=0.5)
    out = add_nodes(Ha, Hb, R, DELTA)
    np.testing.assert_allclose(reconstruct(out), A + B, atol=1e-7)


def test_add_mixed_leaf_and_internal():
    base = np.outer(np.arange(1.0, 5.0), np.arange(1.0, 5.0))
    A = np.block([[base, base], [base, base]])
    B = np.flipud(A)
    Ha = split_leaf(create_tree(A, r=1, delta=1e-12))
    Hb = create_tree(B, r=1, delta=1e-12)
    out = add_nodes(Ha, Hb, R, DELTA)
    np.testing.assert_allclose(reconstruct(out), A + B, atol=1e-8)


def test_multiply_zero_leaf():
    A = np.outer(np.arange(1.0, 5.0), np.arange(1.0, 5.0))
    Ha = create_tree(A, r=1, delta=1e-10)
    Hz = create_tree(np.zeros((4, 4)), r=1, delta=DELTA)
    out = multiply_nodes(Ha, Hz, R, DELTA)
    assert out.rank == 0
    out2 = multiply_nodes(Hz, Ha, R, DELTA)
    assert out2.rank == 0


def test_multiply_two_leaves():
    A = np.array([[1.0, 2.0], [3.0, 4.0]])
    Ha = create_tree(A, r=2, delta=1e-12)
    out = multiply_nodes(Ha, Ha, R, 1e-12)
    np.testing.assert_allclose(reconstruct(out), A @ A, atol=1e-10)


def test_multiply_internal_blocks():
    A = np.outer(np.arange(1.0, 5.0), np.arange(1.0, 5.0))
    H = create_tree(A, r=1, delta=1e-12)
    out = multiply_nodes(H, H, R, 1e-12)
    np.testing.assert_allclose(reconstruct(out), A @ A, atol=1e-9)


def test_h2_grid_small():
    from grid3d import generate_grid_matrix

    A = generate_grid_matrix(k=2, seed=42)
    H = create_tree(A, r=1, delta=DELTA)
    H2 = h2_square(H, R, DELTA)
    A2 = (A @ A).toarray()
    err = np.linalg.norm(reconstruct(H2) - A2) / np.linalg.norm(A2)
    assert err < 0.05


def _rank_r_reference(dense, r, delta):
    """Optymalna aproksymacja rzędu ≤ r z progiem delta (na małej gęstej macierzy)."""
    U, s, Vt = np.linalg.svd(dense, full_matrices=False)
    rank = int(np.count_nonzero(s[:r] >= delta))
    if rank == 0:
        return np.zeros_like(dense)
    return (U[:, :rank] * s[:rank]) @ Vt[:rank, :]


def test_recompression_matches_rank_r_reference():
    rng = np.random.default_rng(7)
    U = rng.standard_normal((8, 4))
    s = np.array([4.0, 2.0, 0.08, 0.01])
    V = np.diag(s) @ rng.standard_normal((4, 6))
    r, delta = 2, 0.15
    node = recompress_uv(U, V, r=r, delta=delta)
    assert node.rank <= r

    dense = U @ V
    approx = reconstruct(node)
    ref = _rank_r_reference(dense, r, delta)

    err_algo = np.linalg.norm(dense - approx, ord="fro")
    err_ref = np.linalg.norm(dense - ref, ord="fro")
    np.testing.assert_allclose(err_algo, err_ref, rtol=1e-10, atol=1e-10)


def test_add_zero_does_not_alias_and_truncates_rank():
    rng = np.random.default_rng(11)
    U = rng.standard_normal((6, 3))
    V = rng.standard_normal((3, 6))
    H = recompress_uv(U, V, r=3, delta=1e-12)
    Z = create_tree(np.zeros(H.shape), r=1, delta=DELTA)

    out = add_nodes(Z, H, r=1, delta=1e-12)
    assert out is not H
    assert out.rank == 1

    dense = reconstruct(H)
    ref = _rank_r_reference(dense, r=1, delta=1e-12)
    np.testing.assert_allclose(reconstruct(out), ref, rtol=1e-10, atol=1e-10)

    leaf = create_tree(np.outer(np.arange(1.0, 5.0), np.arange(1.0, 5.0)), r=1, delta=1e-12)
    Z4 = create_tree(np.zeros(leaf.shape), r=1, delta=DELTA)
    out2 = add_nodes(Z4, leaf, r=2, delta=1e-12)
    assert out2 is not leaf
    np.testing.assert_allclose(reconstruct(out2), reconstruct(leaf), atol=1e-10)


def test_recompress_node_on_internal():
    A = np.eye(8)
    H = create_tree(A, r=1, delta=0.01)
    out = recompress_node(H, r=1, delta=0.01)
    np.testing.assert_allclose(reconstruct(out), A, atol=1e-10)


def test_split_leaf_singular_values_semantics():
    x = np.linspace(1, 6, 12)
    y = np.linspace(1, 8, 16)
    A = np.outer(x, y)
    leaf = create_tree(A, r=1, delta=1e-12)
    split = split_leaf(leaf)

    for child in split.children:
        if child.rank == 0:
            continue
        ref = singular_values_from_factors(child.U, child.V)
        if ref.size < child.rank:
            ref = np.pad(ref, (0, child.rank - ref.size))
        else:
            ref = ref[: child.rank]
        np.testing.assert_allclose(child.singular_values, ref, rtol=1e-12, atol=1e-12)
        block = child.U @ child.V
        s_block = np.linalg.svd(block, compute_uv=False)
        np.testing.assert_allclose(
            child.singular_values[: min(child.rank, s_block.size)],
            s_block[: min(child.rank, s_block.size)],
            rtol=1e-10,
            atol=1e-10,
        )


def test_matvec_consistency_h2():
    from grid3d import generate_grid_matrix

    A = generate_grid_matrix(k=2, seed=1)
    H = create_tree(A, r=1, delta=DELTA)
    H2 = h2_square(H, R, DELTA)
    x = np.random.default_rng(3).random(A.shape[0])
    expected = A @ (A @ x)
    got = matvec(H2, x)
    rel = np.linalg.norm(expected - got) / np.linalg.norm(expected)
    assert rel < 0.05


def test_split_leaf_rank_preserved():
    x = np.linspace(1, 4, 8)
    A = np.outer(x, x)
    leaf = create_tree(A, r=1, delta=1e-10)
    split = split_leaf(leaf)
    blocks = [reconstruct(c) for c in split.children]
    np.testing.assert_allclose(np.block([[blocks[0], blocks[1]], [blocks[2], blocks[3]]]), A)