import numpy as np
from hmatrix_compression import create_tree, tree_stats

def reconstruct(node):
    if node.children is None:
        if node.rank == 0:
            return np.zeros(node.shape)
        return node.U @ node.V

    a, b, c, d = (reconstruct(child) for child in node.children)
    return np.block([[a, b], [c, d]])


def test_zero_matrix():
    A = np.zeros((5, 7))
    tree = create_tree(A, r=1, delta=0.01)

    assert tree.rank == 0


def test_rank_one():
    A = np.outer(np.arange(1, 60), np.arange(1, 65))
    tree = create_tree(A, r=1, delta=1e-6)

    assert tree.rank == 1
    np.testing.assert_allclose(reconstruct(tree), A, atol=1e-8)


def test_split():
    A = np.eye(4)
    tree = create_tree(A, r=1, delta=0.01)

    assert len(tree.children) == 4
    np.testing.assert_allclose(reconstruct(tree), A, atol=1e-10)


def test_odd_dimensions():
    A = np.arange(35).reshape(5, 7)
    tree = create_tree(A, r=1, delta=1e-8)

    np.testing.assert_allclose(reconstruct(tree), A, atol=1e-10)


def test_rank_and_delta():
    A = np.diag([10, 4, 0.2] + [0] * 37)

    tree = create_tree(A, r=2, delta=0.5)

    assert tree.rank == 2
    assert tree.children is None
    np.testing.assert_allclose(
        np.linalg.norm(A - reconstruct(tree)), 0.2, atol=1e-8
    )

    tree = create_tree(A, r=2, delta=0.1)

    assert tree.children is not None
    np.testing.assert_allclose(reconstruct(tree), A, atol=1e-8)

    tree = create_tree(A, r=1, delta=0.5)

    assert tree.children is not None


def test_noisy_matrix():
    rng = np.random.default_rng(42)

    x = np.linspace(1, 2, 128)
    A = np.outer(x, x) + rng.normal(0, 0.001, (128, 128))

    tree = create_tree(A, r=1, delta=0.1)
    B = reconstruct(tree)

    error = np.linalg.norm(A - B, ord=2)

    assert tree.rank == 1
    assert 0 < error < 0.1
    


def test_tree_stats():
    A = np.ones((4, 4))
    tree = create_tree(A, r=1, delta=0.01)
    stats = tree_stats(tree)

    assert stats["nodes"] == 1
    assert stats["leaves"] == 1
    assert stats["zero_leaves"] == 0
    assert stats["ranks"] == {1: 1}
    assert stats["factor_values"] == 8
    assert stats["singular_values"] == 1



def test_delta_boundary():
    A = np.diag([8.0, 2.0] + [0.0] * 38)

    tree = create_tree(A, r=1, delta=2.1)

    assert tree.children is None
    assert tree.rank == 1
    np.testing.assert_allclose(
        np.linalg.norm(A - reconstruct(tree), ord=2),
        2.0,
        atol=1e-8
    )

    tree = create_tree(A, r=1, delta=1.9)

    assert tree.children is not None
    np.testing.assert_allclose(reconstruct(tree), A, atol=1e-8)


def test_rank_greater_than_dimensions():
    A = np.diag([3.0, 2.0, 1.0])

    tree = create_tree(A, r=4, delta=0.1)

    assert tree.rank == 3
    assert tree.children is None
    np.testing.assert_allclose(reconstruct(tree), A)


def test_values_below_delta():
    A = np.full((3, 4), 0.01)

    tree = create_tree(A, r=1, delta=0.1)

    assert tree.rank == 0
    np.testing.assert_allclose(reconstruct(tree), np.zeros_like(A))


def test_rectangular_matrix():
    A = np.outer(np.arange(1, 41), np.arange(1, 61))

    tree = create_tree(A, r=1, delta=1e-6)

    assert tree.shape == (40, 60)
    assert tree.rank == 1
    np.testing.assert_allclose(reconstruct(tree), A, atol=1e-8)

