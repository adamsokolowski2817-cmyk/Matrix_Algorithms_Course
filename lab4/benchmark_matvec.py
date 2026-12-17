"""pelny benchmark mnozenia macierzy hierarchicznej przez wektor."""

import csv
from pathlib import Path
from time import perf_counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from grid3d import generate_grid_matrix
from hmatrix_compression import create_tree, tree_stats
from matvec import matvec
from reconstruction import reconstruct

K_VALUES = (2, 3, 4)  
R = 1
DELTA = 1e-8
REPEATS = 7
SEED = 42
RECONSTRUCT_MAX_N = 4096  #
OUTPUT_DIR = Path(__file__).resolve().parent / "wyniki_matvec"


def measure_time(function):
    """Zwraca mediane czasu jednego wywolania [s].

    Dla bardzo szybkich funkcji mierzy wiele wywolan w jednej probce.
    """
    for _ in range(2):
        function()  # rozgrzewka

    start = perf_counter()
    for _ in range(3):
        function()
    estimated = max((perf_counter() - start) / 3, 1e-8)
    batch = min(100_000, max(1, round(0.08 / estimated)))

    samples = []
    for _ in range(REPEATS):
        start = perf_counter()
        for _ in range(batch):
            function()
        samples.append((perf_counter() - start) / batch)

    return float(np.median(samples)), batch


def create_plots(results, alpha, beta):
    plt.rcParams.update({
        "font.size": 11,
        "axes.titlesize": 14,
        "axes.labelsize": 11,
        "figure.facecolor": "white",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "savefig.facecolor": "white",
    })

    sizes = np.array([row["N"] for row in results])
    h_times = np.array([row["czas_h_s"] for row in results])
    csr_times = np.array([row["czas_csr_s"] for row in results])
    fitted_x = np.geomspace(sizes.min(), sizes.max(), 200)

    
    fig, ax = plt.subplots(figsize=(9, 5.3))
    ax.loglog(sizes, h_times * 1000, "o-", lw=2.3, markersize=8,
              label="Hierarchiczne Hx")
    ax.loglog(sizes, csr_times * 1000, "s-", lw=2, markersize=7,
              label="SciPy CSR (odniesienie)")
    ax.loglog(fitted_x, alpha * fitted_x ** beta * 1000, "--", lw=2,
              label=f"Dopasowanie Hx: β = {beta:.2f}")
    ax.set_xticks(sizes, [str(n) for n in sizes])
    ax.set_xlabel("Rozmiar macierzy N × N")
    ax.set_ylabel("Czas jednego mnożenia [ms]")
    ax.set_title("Mnożenie macierzy przez wektor — czasy")
    ax.grid(True, which="both", alpha=0.22)
    ax.legend(loc="best")
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / "01_czasy_mnozenia.png", dpi=220)
    plt.close(fig)

    
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    axes[0].plot(sizes, [row["czas_kompresji_s"] for row in results],
                 "o-", lw=2, markersize=7)
    axes[0].set_title("Czas kompresji (osobny etap)")
    axes[0].set_ylabel("Czas [s]")
    axes[1].plot(sizes, [row["wezly"] for row in results],
                 "o-", lw=2, markersize=7)
    axes[1].set_title("Rozmiar drzewa hierarchicznego")
    axes[1].set_ylabel("Liczba węzłów")
    for ax in axes:
        ax.set_xticks(sizes, [str(n) for n in sizes])
        ax.set_xlabel("Rozmiar macierzy N × N")
        ax.grid(True, alpha=0.22)
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / "02_kompresja_i_drzewo.png", dpi=220)
    plt.close(fig)

    
    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.semilogy(sizes, [row["blad_kwadratowy"] for row in results],
                "o-", lw=2, markersize=8)
    ax.set_xticks(sizes, [str(n) for n in sizes])
    ax.set_xlabel("Rozmiar macierzy N × N")
    ax.set_ylabel("Błąd ||Ax − Hx||₂²")
    ax.set_title("Weryfikacja poprawności mnożenia")
    ax.grid(True, which="both", alpha=0.22)
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / "03_blad_mnozenia.png", dpi=220)
    plt.close(fig)


def main():
    OUTPUT_DIR.mkdir(exist_ok=True)
    results = []

    for k in K_VALUES:
        A = generate_grid_matrix(k, seed=SEED)
        N = A.shape[0]

        start = perf_counter()
        H = create_tree(A, r=R, delta=DELTA)
        compression_time = perf_counter() - start

        x = np.random.default_rng(SEED).random(N)
        expected = A @ x  # Referencja: oryginalna macierz CSR
        calculated = matvec(H, x)
        np.testing.assert_allclose(calculated, expected, rtol=1e-8, atol=1e-8)

        difference = expected - calculated
        squared_error = float(np.dot(difference, difference))
        relative_error = float(np.linalg.norm(difference) / np.linalg.norm(expected))

        
        reconstruction_error = None
        if N <= RECONSTRUCT_MAX_N:
            dense_H = reconstruct(H)
            np.testing.assert_allclose(dense_H @ x, calculated,
                                       rtol=1e-8, atol=1e-8)
            reconstruction_error = float(
                np.linalg.norm(A.toarray() - dense_H, ord="fro")
                / np.linalg.norm(A.data)
            )
            del dense_H

        h_time, h_batch = measure_time(lambda: matvec(H, x))
        csr_time, csr_batch = measure_time(lambda: A @ x)

        stats = tree_stats(H)
        row = {
            "k": k,
            "N": N,
            "niezerowe": A.nnz,
            "wezly": stats["nodes"],
            "liscie": stats["leaves"],
            "liscie_zerowe": stats["zero_leaves"],
            "wartosci_czynnikow": stats["factor_values"],
            "wartosci_osobliwe": stats["singular_values"],
            "czas_kompresji_s": compression_time,
            "czas_h_s": h_time,
            "czas_csr_s": csr_time,
            "ile_wywołan_h_w_probce": h_batch,
            "ile_wywołan_csr_w_probce": csr_batch,
            "csr_szybszy_razy": h_time / csr_time,
            "blad_kwadratowy": squared_error,
            "blad_wzgledny": relative_error,
            "blad_rekonstrukcji_wzgledny": reconstruction_error,
            "pamiec_csr_danych_B": A.data.nbytes + A.indices.nbytes + A.indptr.nbytes,
            
            "pamiec_czynnikow_B": 8 * (stats["factor_values"] + stats["singular_values"]),
        }
        results.append(row)

        print(f"\nk={k}: N={N}, niezerowe={A.nnz}, wezly={stats['nodes']}")
        print(f"Kompresja: {compression_time:.4f} s")
        print(f"Hx: {h_time * 1000:.4f} ms | CSR: {csr_time * 1000:.4f} ms")
        print(f"CSR szybszy ~{h_time / csr_time:.1f} razy")
        print(f"||Ax-Hx||²: {squared_error:.3e} | blad wzgledny: {relative_error:.3e}")
        if reconstruction_error is not None:
            print(f"Blad wzgledny rekonstrukcji: {reconstruction_error:.3e}")
        print("TEST PASSED")

    sizes = np.array([row["N"] for row in results], dtype=float)
    times = np.array([row["czas_h_s"] for row in results])
    beta, log_alpha = np.polyfit(np.log(sizes), np.log(times), 1)
    alpha = float(np.exp(log_alpha))
    fitted_log_times = log_alpha + beta * np.log(sizes)
    r_squared = 1.0 - float(
        np.sum((np.log(times) - fitted_log_times) ** 2)
        / np.sum((np.log(times) - np.log(times).mean()) ** 2)
    )

    print(f"\nDopasowanie: t(N) = {alpha:.6e} * N^{beta:.4f} [s]")
    print(f"R² w skali logarytmicznej: {r_squared:.5f}")

    csv_file = OUTPUT_DIR / "wyniki_matvec.csv"
    with csv_file.open("w", encoding="utf-8-sig", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=results[0].keys(), delimiter=";")
        writer.writeheader()
        writer.writerows(results)

    create_plots(results, alpha, beta)
    print(f"\nZapisano pliki CSV i 3 wykresy w: {OUTPUT_DIR}")


if __name__ == "__main__":
    main()
