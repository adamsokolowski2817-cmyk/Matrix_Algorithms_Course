from csv import DictWriter
from pathlib import Path
from time import perf_counter

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

from compression import create_tree, tree_stats


# Zdjęcie i katalog wyników. Bok nie przekracza 500 pikseli.
IMAGE_PATH = Path(__file__).parent / "images" / "cinque-terre.jpg"
OUTPUT_DIR = Path(__file__).parent / "wyniki"
MAX_SIDE = 500

# σ_1 to największa wartość osobliwa kanału.
# σ_{2k} to wartość o tym numerze, licząc od 1.
DWA_K = 20
RANKS = (1, 4)

# Kolor liścia zależy od rzędu zapisanego w drzewie.
RANK_COLORS = np.array(
    [
        [40, 40, 40],
        [37, 99, 235],
        [5, 150, 105],
        [234, 179, 8],
        [220, 38, 38],
        [147, 51, 234],
    ],
    dtype=np.uint8,
)


def reconstruct(node):
    if node.children is None:
        if node.rank == 0:
            return np.zeros(node.shape)
        return node.U @ node.V

    quarters = [reconstruct(child) for child in node.children]
    return np.block([[quarters[0], quarters[1]], [quarters[2], quarters[3]]])


def load_hsv(path):
    image = Image.open(path).convert("RGB")
    image.thumbnail((MAX_SIDE, MAX_SIDE))
    hsv = image.convert("HSV")
    channels = {
        name: np.asarray(hsv.getchannel(name), dtype=np.float64)
        for name in ("H", "S", "V")
    }
    return image, channels


def singular_values(channel):
    return np.linalg.svd(channel, compute_uv=False)


def thresholds(values):
    # Indeks w tablicy jest o jeden mniejszy niż numer σ.
    index = min(DWA_K, values.size) - 1
    sigma1 = float(values[0])
    sigma_2k = float(values[index])
    # Obcięte SVD w kompresji bywa o ulp mniejsze niż pełne widmo.
    # Próg minimalnie poniżej σ zostawia właściwy rząd liścia.
    scale = 1 - 1e-10
    return {
        "sigma1": sigma1 * scale,
        "sigma2k": sigma_2k * scale,
        "sigma2k_polowa": sigma_2k / 2 * scale,
    }


def save_channel(values, path):
    pixels = np.clip(np.rint(values), 0, 255).astype(np.uint8)
    plt.imsave(path, pixels, cmap='hsv',vmin=0, vmax=255)
    # Image.fromarray(pixels, mode="L").save(path)


def save_hsv(h, s, v, path):
    planes = [np.clip(np.rint(values), 0, 255).astype(np.uint8) for values in (h, s, v)]
    hsv = np.dstack(planes)
    Image.fromarray(hsv, mode="HSV").convert("RGB").save(path)


def draw_structure(node, canvas, top, left):
    if node.children is None:
        color = RANK_COLORS[min(node.rank, len(RANK_COLORS) - 1)]
        rows, cols = node.shape
        canvas[top : top + rows, left : left + cols] = color
        canvas[top, left : left + cols] = 0
        canvas[top : top + rows, left] = 0
        return

    top_left, top_right, bottom_left, bottom_right = node.children
    draw_structure(top_left, canvas, top, left)
    draw_structure(top_right, canvas, top, left + top_left.shape[1])
    draw_structure(bottom_left, canvas, top + top_left.shape[0], left)
    draw_structure(
        bottom_right,
        canvas,
        top + top_left.shape[0],
        left + top_left.shape[1],
    )


def structure_image(tree):
    canvas = np.zeros((tree.shape[0], tree.shape[1], 3), dtype=np.uint8)
    draw_structure(tree, canvas, 0, 0)
    return canvas


def plot_spectrum(spectra, path):
    figure, axis = plt.subplots(figsize=(8, 4.5))

    for name, values in spectra.items():
        shown = values[:DWA_K]
        axis.semilogy(np.arange(1, shown.size + 1), shown, marker="o", label=name)

    axis.set_xlabel("Numer wartości osobliwej")
    axis.set_ylabel("Wartość osobliwa")
    axis.set_title("Widmo wartości osobliwych kanałów H, S i V")
    axis.grid(True, which="both", alpha=0.3)
    axis.legend()
    figure.tight_layout()
    figure.savefig(path, dpi=140)
    plt.close(figure)


def compression_ratio(channel, tree):
    stats = tree_stats(tree)
    stored = stats["factor_values"] + stats["singular_values"]
    ratio = channel.size / stored if stored else float("inf")
    return stats, ratio


def run_case(name, channels, chosen, output_dir):
    output_dir.mkdir(parents=True, exist_ok=True)
    reconstructed = {}
    rows = []

    for channel_name, channel in channels.items():
        delta = chosen[channel_name][name]
        start = perf_counter()
        tree = create_tree(channel, chosen["r"], delta)
        elapsed = perf_counter() - start

        restored = reconstruct(tree)
        stats, ratio = compression_ratio(channel, tree)
        error = np.linalg.norm(channel - restored) / np.linalg.norm(channel)
        reconstructed[channel_name] = restored

        save_channel(restored, output_dir / f"{channel_name}.png")
        Image.fromarray(structure_image(tree)).save(output_dir / f"struktura_{channel_name}.png")

        rows.append(
            {
                "przypadek": f"r{chosen['r']}_{name}",
                "kanal": channel_name,
                "r": chosen["r"],
                "prog": name,
                "delta": delta,
                "czas_s": elapsed,
                "blad": error,
                "liscie": stats["leaves"],
                "kompresja": ratio,
            }
        )

    save_hsv(
        reconstructed["H"],
        reconstructed["S"],
        reconstructed["V"],
        output_dir / "zlozenie.png",
    )
    return rows


def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    image, channels = load_hsv(IMAGE_PATH)
    image.save(OUTPUT_DIR / "oryginal.png")

    for name, channel in channels.items():
        save_channel(channel, OUTPUT_DIR / f"{name}.png")

    spectra = {name: singular_values(channel) for name, channel in channels.items()}
    plot_spectrum(spectra, OUTPUT_DIR / "widmo.png")

    with (OUTPUT_DIR / "widmo.csv").open("w", newline="", encoding="utf-8") as file:
        writer = DictWriter(file, fieldnames=["kanal", "numer", "sigma"])
        writer.writeheader()
        for name, values in spectra.items():
            for number, sigma in enumerate(values[:DWA_K], start=1):
                writer.writerow({"kanal": name, "numer": number, "sigma": sigma})

    channel_thresholds = {name: thresholds(values) for name, values in spectra.items()}
    all_rows = []

    for rank in RANKS:
        for threshold_name in ("sigma1", "sigma2k", "sigma2k_polowa"):
            chosen = {"r": rank, **channel_thresholds}
            case_dir = OUTPUT_DIR / f"r{rank}_{threshold_name}"
            all_rows.extend(run_case(threshold_name, channels, chosen, case_dir))

    fieldnames = [
        "przypadek",
        "kanal",
        "r",
        "prog",
        "delta",
        "czas_s",
        "blad",
        "liscie",
        "kompresja",
    ]
    with (OUTPUT_DIR / "podsumowanie.csv").open("w", newline="", encoding="utf-8") as file:
        writer = DictWriter(file, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(all_rows)

    print(f"{'Przypadek':<22} {'Kanał':<6} {'Czas [s]':<10} {'Błąd':<10} {'Kompresja'}")
    for row in all_rows:
        print(
            f"{row['przypadek']:<22} {row['kanal']:<6} {row['czas_s']:<10.3f} "
            f"{row['blad']:<10.4f} {row['kompresja']:.2f}x"
        )


if __name__ == "__main__":
    main()
