import numpy as np
from scipy.sparse import coo_matrix


def generate_grid_matrix(k, seed=42):
    side = 2 ** k
    n = side ** 3

    rng = np.random.default_rng(seed)

    rows = []
    cols = []
    values = []

    for z in range(side):
        for y in range(side):
            for x in range(side):
                i = z * side * side + y * side + x

                neighbors = [
                    (x + 1, y, z),
                    (x, y + 1, z),
                    (x, y, z + 1)
                ]

                for nx, ny, nz in neighbors:
                    if nx >= side or ny >= side or nz >= side:
                        continue

                    j = nz * side * side + ny * side + nx
                    weight = rng.uniform(0.5, 1.5)

                    rows.extend([i, j])
                    cols.extend([j, i])
                    values.extend([weight, weight])

    return coo_matrix(
        (values, (rows, cols)),
        shape=(n, n)
    ).tocsr()
