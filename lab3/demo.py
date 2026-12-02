import numpy as np
from compression import create_tree, tree_stats
from time import perf_counter

def print_tree(node, level=0):
    indent = "  " * level

    if node.children is not None:
        print(f"{indent}Podział {node.shape}")
        for child in node.children:
            print_tree(child, level + 1)
    else:
        print(f"{indent}Liść {node.shape}, rank = {node.rank}")


def reconstruct(node):
    if node.children is None:
        if node.rank == 0:
            return np.zeros(node.shape)
        return node.U @ node.V

    a, b, c, d = (reconstruct(child) for child in node.children)
    return np.block([[a, b], [c, d]])


def count_values(node):
    if node.children is not None:
        return sum(count_values(child) for child in node.children)

    if node.rank == 0:
        return 0

    return node.U.size + node.V.size


A = np.zeros((8, 8))
A[:4, :4] = np.outer([1, 2, 3, 4], [1, 1, 1, 1])
A[:4, 4:] = 2
A[4:, :4] = 3
A[4:, 4:] = 4 *np.eye(4)

r = 1
delta = 0.1
tree = create_tree(A, r, delta)
B = reconstruct(tree)

print("Macierz oryginalna:")
print(A)

print("\nStruktura drzewa:")
print_tree(tree)

print("\nBłąd rekonstrukcji:", np.linalg.norm(A - B))
print("Elementy oryginalne:", A.size)
print("Elementy po kompresji:", count_values(tree))
print("Stosunek kompresji:", A.size / count_values(tree))


# Statystyki drzewa 
stats = tree_stats(tree)

print("\nStatystyki drzewa:")
print("Liczba węzłów:", stats["nodes"])
print("Liczba liści:", stats["leaves"])
print("Liście zerowe:", stats["zero_leaves"])
print("Rozkład rang:", stats["ranks"])
print("Wartości w U i V:", stats["factor_values"])
print("Zapisane wartości osobliwe:", stats["singular_values"])


print("\nTest wydajności:")
print(f"{'Rozmiar':<12} {'Czas [s]':<12} {'Błąd':<14} {'Kompresja'}")

rng = np.random.default_rng(42)

for n in [64, 128, 256, 512, 1000, 1500, 2000, 3000, 4000, 5000, 10000, 20000]:
    A = np.zeros((n, n))
    mid = n // 2

    for i in [0, mid]:
        for j in [0, mid]:
            A[i:i+mid, j:j+mid] = np.outer(
                rng.random(mid),
                rng.random(mid)
            )

    start = perf_counter()
    tree = create_tree(A, r=1, delta=1e-6)
    elapsed = perf_counter() - start

    B = reconstruct(tree)
    error = np.linalg.norm(A - B) / np.linalg.norm(A)
    ratio = A.size / count_values(tree)

    print(f"{n}x{n:<7} {elapsed:<12.4f} {error:<14.2e} {ratio:.2f}x")
    


