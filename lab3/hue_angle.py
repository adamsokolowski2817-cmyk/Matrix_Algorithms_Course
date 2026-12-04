from pathlib import Path

import numpy as np
from PIL import Image

from compression import create_tree
from hsv_benchmark import (
    IMAGE_PATH,
    compression_ratio,
    load_hsv,
    reconstruct,
    save_hsv,
    singular_values,
    thresholds,
)

RANK = 4

# Zadany próg σ20 / 2 oraz własny, łagodniejszy próg σ150.
CASES = (("sigma20_polowa", None), ("sigma150", 150))


# Odcień w HSV jest kątem: 0 i 255 oznaczają ten sam czerwony.
# Zwykła macierz widzi w tym miejscu skok, więc kodujemy kąt jako sin i cos.
def angle_channels(hue):
    theta = hue / 255.0 * 2.0 * np.pi
    cosine = (np.cos(theta) + 1.0) * 127.5
    sine = (np.sin(theta) + 1.0) * 127.5
    return cosine, sine


def hue_from_angle(cosine, sine):
    cosine = cosine / 127.5 - 1.0
    sine = sine / 127.5 - 1.0
    theta = np.atan2(sine, cosine) % (2.0 * np.pi)
    return theta / (2.0 * np.pi) * 255.0


def delta_for(channel, number):
    values = singular_values(channel)
    if number is None:
        return thresholds(values)["sigma2k_polowa"]
    # Ten sam drobny margines co w thresholds().
    return float(values[number - 1]) * (1 - 1e-10)


def compress(channel, number):
    tree = create_tree(channel, RANK, delta_for(channel, number))
    stats, _ = compression_ratio(channel, tree)
    stored = stats["factor_values"] + stats["singular_values"]
    return reconstruct(tree), stored


def rgb_error(original, h, s, v):
    planes = [np.clip(np.rint(values), 0, 255).astype(np.uint8) for values in (h, s, v)]
    rgb = np.asarray(Image.fromarray(np.dstack(planes), mode="HSV").convert("RGB"), dtype=float)
    return np.linalg.norm(original - rgb) / np.linalg.norm(original)


def main():
    output_dir = Path(__file__).parent / "wyniki" / "kat"
    output_dir.mkdir(parents=True, exist_ok=True)
    image, channels = load_hsv(IMAGE_PATH)
    original = np.asarray(image, dtype=float)
    pixels = 3 * channels["H"].size

    for name, number in CASES:
        hue, hue_stored = compress(channels["H"], number)
        saturation, saturation_stored = compress(channels["S"], number)
        value, value_stored = compress(channels["V"], number)
        shared = saturation_stored + value_stored

        cosine, sine = angle_channels(channels["H"])
        cosine, cosine_stored = compress(cosine, number)
        sine, sine_stored = compress(sine, number)
        angle_hue = hue_from_angle(cosine, sine)

        plain_error = rgb_error(original, hue, saturation, value)
        angle_error = rgb_error(original, angle_hue, saturation, value)
        plain_ratio = pixels / (hue_stored + shared)
        angle_ratio = pixels / (cosine_stored + sine_stored + shared)

        save_hsv(hue, saturation, value, output_dir / f"zwykly_{name}.png")
        save_hsv(angle_hue, saturation, value, output_dir / f"kat_{name}.png")

        print(f"{name}, r = {RANK}")
        print(f"  zwykły odcień: błąd RGB {plain_error:.3f}, kompresja zdjęcia {plain_ratio:.1f}x")
        print(f"  sin i cos:     błąd RGB {angle_error:.3f}, kompresja zdjęcia {angle_ratio:.1f}x")


if __name__ == "__main__":
    main()
