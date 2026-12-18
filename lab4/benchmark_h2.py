"""Benchmark H^2 dla macierzy siatki 3D (k=2,3,4)."""

from __future__ import annotations

import csv
from pathlib import Path
from time import perf_counter

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from grid3d import generate_grid_matrix
from hmatrix_arithmetic import h2_square
from hmatrix_compression import create_tree, tree_stats
from matvec import matvec
from reconstruction import reconstruct

K_VALUES = (2, 3, 4)
R = 1
DELTA = 1e-8
REPEATS = 5
BUILD_REPEATS = 3
SEED = 42
PROBES = 8
RECONSTRUCT_MAX_N = 512
OUTPUT_DIR = Path(__file__).resolve().parent / "wyniki_h2"


def measure_time(function):
    for _ in range(2):
        function()
    start = perf_counter()
    for _ in range(2):
        function()
    estimated = max((perf_counter() - start) / 2, 1e-9)
    batch = min(50_000, max(1, round(0.05 / estimated)))
    samples = []
    for _ in range(REPEATS):
        start = perf_counter()
        for _ in range(batch):
            function()
        samples.append((perf_counter() - start) / batch)
    return float(np.median(samples)), batch


def median_build_time(builder, repeats: int = BUILD_REPEATS):
    """Mediana czasu kilku niezależnych budów (np. H² lub A²)."""
    samples = []
    last = None
    for _ in range(repeats):
        start = perf_counter()
        last = builder()
        samples.append(perf_counter() - start)
    return float(np.median(samples)), last


def matvec_squared_error(H2, A2_sparse, n, seed):
    """Średni względny błąd ||A²x - H²x|| bez gęstej macierzy N×N."""
    rng = np.random.default_rng(seed)
    ratios = []
    for _ in range(PROBES):
        x = rng.random(n)
        expected = A2_sparse @ x
        got = matvec(H2, x)
        denom = np.linalg.norm(expected)
        if denom == 0:
            continue
        ratios.append(np.linalg.norm(expected - got) / denom)
    return float(np.mean(ratios)) if ratios else 0.0


def create_plots(results, alpha, beta):
    plt.rcParams.update({
        "font.size": 11,
        "axes.titlesize": 14,
        "axes.labelsize": 11,
        "figure.facecolor": "white",
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    sizes = np.array([row["N"] for row in results])
    h2_build = np.array([row["czas_budowy_h2_s"] for row in results])
    a2_build = np.array([row["czas_budowy_a2_csr_s"] for row in results])
    h2_mv = np.array([row["czas_matvec_h2_s"] for row in results])
    a2_mv = np.array([row["czas_matvec_a2_csr_s"] for row in results])
    fitted_x = np.geomspace(sizes.min(), sizes.max(), 200)

    fig, axes = plt.subplots(1, 2, figsize=(12, 5.2))

    ax = axes[0]
    ax.loglog(sizes, h2_build * 1000, "o-", lw=2.3, markersize=8, label="Budowa H²")
    ax.loglog(sizes, a2_build * 1000, "s-", lw=2, markersize=7, label="Budowa A² (CSR)")
    ax.loglog(fitted_x, alpha * fitted_x ** beta * 1000, "--", lw=2,
              label=f"Dopasowanie H²: β = {beta:.2f}")
    ax.set_xticks(sizes, [str(n) for n in sizes])
    ax.set_xlabel("Rozmiar macierzy N × N")
    ax.set_ylabel("Czas budowy [ms]")
    ax.set_title("Budowa H² vs A² = A @ A")
    ax.grid(True, which="both", alpha=0.22)
    ax.legend(loc="best")

    ax = axes[1]
    ax.loglog(sizes, h2_mv * 1000, "o-", lw=2.3, markersize=8, label="Mnożenie H²x")
    ax.loglog(sizes, a2_mv * 1000, "s-", lw=2, markersize=7, label="Mnożenie A²x (CSR)")
    ax.set_xticks(sizes, [str(n) for n in sizes])
    ax.set_xlabel("Rozmiar macierzy N × N")
    ax.set_ylabel("Czas jednego matvec [ms]")
    ax.set_title("Mnożenie przez wektor")
    ax.grid(True, which="both", alpha=0.22)
    ax.legend(loc="best")

    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / "01_czasy_h2.png", dpi=220)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    axes[0].plot(sizes, [row["wezly_h"] for row in results], "o-", label="H")
    axes[0].plot(sizes, [row["wezly_h2"] for row in results], "s-", label="H²")
    axes[0].set_title("Liczba węzłów drzewa")
    axes[0].legend()
    axes[1].semilogy(sizes, [row["blad_matvec_wzgledny"] for row in results], "o-")
    axes[1].set_title("Błąd ||A²x − H²x|| / ||A²x||")
    for ax in axes:
        ax.set_xticks(sizes, [str(n) for n in sizes])
        ax.set_xlabel("N")
        ax.grid(True, alpha=0.22)
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / "02_drzewo_i_blad.png", dpi=220)
    plt.close(fig)


def main():
    OUTPUT_DIR.mkdir(exist_ok=True)
    results = []

    for k in K_VALUES:
        A = generate_grid_matrix(k, seed=SEED)
        N = A.shape[0]

        start = perf_counter()
        H = create_tree(A, r=R, delta=DELTA)
        t_compress = perf_counter() - start

        stats_h = tree_stats(H)

        t_h2_build, H2 = median_build_time(lambda: h2_square(H, R, DELTA))
        t_a2_build, A2 = median_build_time(lambda: A @ A)

        stats_h2 = tree_stats(H2)

        matvec_err = matvec_squared_error(H2, A2, N, SEED + k)

        frob_err = None
        if N <= RECONSTRUCT_MAX_N:
            A2_dense = A2.toarray()
            frob_err = float(
                np.linalg.norm(reconstruct(H2) - A2_dense, ord="fro")
                / np.linalg.norm(A2_dense, ord="fro")
            )

        x_probe = np.random.default_rng(SEED).random(N)
        h2_mv_time, h2_mv_batch = measure_time(lambda: matvec(H2, x_probe))
        a2_mv_time, a2_mv_batch = measure_time(lambda: A2 @ x_probe)

        row = {
            "k": k,
            "N": N,
            "czas_kompresji_h_s": t_compress,
            "czas_budowy_h2_s": t_h2_build,
            "czas_budowy_a2_csr_s": t_a2_build,
            "czas_matvec_h2_s": h2_mv_time,
            "czas_matvec_a2_csr_s": a2_mv_time,
            "powtorzenia_budowy": BUILD_REPEATS,
            "wezly_h": stats_h["nodes"],
            "wezly_h2": stats_h2["nodes"],
            "liscie_h2": stats_h2["leaves"],
            "blad_matvec_wzgledny": matvec_err,
            "blad_frobeniusza_wzgledny": frob_err,
            "probki_matvec_h2": h2_mv_batch,
            "probki_matvec_a2": a2_mv_batch,
        }
        results.append(row)

        print(f"\nk={k}, N={N}")
        print(f"Kompresja H: {t_compress:.3f} s")
        print(f"Budowa H² (mediana x{BUILD_REPEATS}): {t_h2_build:.3f} s")
        print(f"Budowa A² CSR (mediana x{BUILD_REPEATS}): {t_a2_build:.3f} s")
        print(f"Matvec H²x: {h2_mv_time * 1000:.4f} ms | A²x: {a2_mv_time * 1000:.4f} ms")
        print(f"Błąd matvec: {matvec_err:.3e}", end="")
        if frob_err is not None:
            print(f" | Frobeniusz (N≤{RECONSTRUCT_MAX_N}): {frob_err:.3e}")
        else:
            print(" | Frobeniusz: pominięto (duże N)")
        print(f"Węzły H/H²: {stats_h['nodes']}/{stats_h2['nodes']}")

    sizes = np.array([row["N"] for row in results], dtype=float)
    times = np.array([row["czas_budowy_h2_s"] for row in results])
    beta, log_alpha = np.polyfit(np.log(sizes), np.log(times), 1)
    alpha = float(np.exp(log_alpha))

    print(f"\nDopasowanie budowy H²: t(N) = {alpha:.6e} * N^{beta:.4f} [s]")

    csv_path = OUTPUT_DIR / "wyniki_h2.csv"
    with csv_path.open("w", encoding="utf-8-sig", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=results[0].keys(), delimiter=";")
        writer.writeheader()
        writer.writerows(results)

    create_plots(results, alpha, beta)
    print(f"Zapisano CSV i wykresy w {OUTPUT_DIR}")


if __name__ == "__main__":
    main()