import csv
import math
from pathlib import Path


base = Path(__file__).resolve().parent
rows = []

with (base / "binet_algorithms_n1_1000_c32.csv").open(encoding="ascii") as f:
    for row in csv.DictReader(f):
        rows.append({
            "n": int(row["n"]),
            "algorithm": row["algorithm"],
            "time": float(row["time_s"]),
            "classic": float(row["classic_check_s"]),
            "freivalds": float(row["freivalds_check_s"]),
        })

# Punkty zmierzone osobno, po zakonczeniu serii 1..1000.
extra = [
    (1024, "inverse_binet", 1.0838778, 1.0142261, 0.0569221),
    (1024, "lu_binet", 0.9367798, 1.0198877, 0.0844818),
    (1536, "inverse_binet", 3.7011007, 3.5566085, 0.1275953),
    (1536, "lu_binet", 2.9616947, 3.5992219, 0.1920830),
    (2000, "inverse_binet", 7.9418456, 8.1142884, 0.2184664),
    (2000, "lu_binet", 5.8573583, 8.1042597, 0.3307220),
]

for n, algorithm, time, classic, freivalds in extra:
    rows.append({
        "n": n,
        "algorithm": algorithm,
        "time": time,
        "classic": classic,
        "freivalds": freivalds,
    })


def series(name):
    return [row for row in rows if row["algorithm"] == name]


def slope(points, key):
    # Nachylenie log(czas) wzgledem log(n) dla n >= 128.
    selected = [row for row in points if row["n"] >= 128 and row[key] > 0]
    xs = [math.log(row["n"]) for row in selected]
    ys = [math.log(row[key]) for row in selected]
    x_mean = sum(xs) / len(xs)
    y_mean = sum(ys) / len(ys)
    numerator = sum((x - x_mean) * (y - y_mean) for x, y in zip(xs, ys))
    denominator = sum((x - x_mean) ** 2 for x in xs)
    return numerator / denominator


def write_check(path, points):
    with path.open("w", encoding="ascii", newline="\n") as f:
        f.write("# n classic_s freivalds_s\n")
        for row in points:
            f.write(f"{row['n']} {row['classic']:.8g} {row['freivalds']:.8g}\n")


def write_complexity(path, points):
    anchor = next(row for row in points if row["n"] == 1000)
    with path.open("w", encoding="ascii", newline="\n") as f:
        f.write("# n algorithm_s freivalds_s n2_algorithm n3_algorithm n2_freivalds\n")
        for row in points:
            scale = row["n"] / 1000
            f.write(
                f"{row['n']} {row['time']:.8g} {row['freivalds']:.8g} "
                f"{anchor['time'] * scale * scale:.8g} "
                f"{anchor['time'] * scale * scale * scale:.8g} "
                f"{anchor['freivalds'] * scale * scale:.8g}\n"
            )


inverse = series("inverse_binet")
lu = series("lu_binet")
write_check(base / "plot_freivalds_inverse.dat", inverse)
write_check(base / "plot_freivalds_lu.dat", lu)
write_complexity(base / "plot_complexity_inverse.dat", inverse)
write_complexity(base / "plot_complexity_lu.dat", lu)

compare_n = [128, 256, 384, 512, 768, 1000]
strassen_inverse = {
    128: 0.0283614, 256: 0.2103281, 384: 0.8509388,
    512: 1.8685703, 768: 5.3233836, 1000: 13.1141224,
}
laderman_inverse = {
    128: 0.0285425, 256: 0.2587603, 384: 0.7017075,
    512: 1.7430445, 768: 6.4387458, 1000: 14.8234361,
}
strassen_lu = {
    128: 0.0179793, 256: 0.1335245, 384: 0.5407493,
    512: 1.13846, 768: 3.2801177, 1000: 8.2775213,
}
strassen_lu_fast = {
    128: 0.00909275, 256: 0.0674146, 384: 0.2578217,
    512: 0.4131084, 768: 1.42127, 1000: 3.6891199,
}

by_key = {(row["n"], row["algorithm"]): row for row in rows}

with (base / "plot_compare_inverse.dat").open("w", encoding="ascii", newline="\n") as f:
    f.write("# n binet strassen laderman\n")
    for n in compare_n:
        binet = by_key[(n, "inverse_binet")]["time"]
        f.write(f"{n} {binet:.8g} {strassen_inverse[n]:.8g} {laderman_inverse[n]:.8g}\n")

with (base / "plot_compare_lu.dat").open("w", encoding="ascii", newline="\n") as f:
    f.write("# n binet strassen strassen_triangular\n")
    for n in compare_n:
        binet = by_key[(n, "lu_binet")]["time"]
        f.write(f"{n} {binet:.8g} {strassen_lu[n]:.8g} {strassen_lu_fast[n]:.8g}\n")


def crossover(points):
    for row in points:
        if row["n"] >= 32 and row["freivalds"] < row["classic"]:
            later = [item for item in points if item["n"] >= row["n"]]
            if all(item["freivalds"] < item["classic"] for item in later):
                return row["n"]
    return None


print("Nachylenie odwracania, n>=128:", round(slope(inverse, "time"), 3))
print("Nachylenie LU, n>=128:", round(slope(lu, "time"), 3))
print("Nachylenie Freivaldsa odwrotnosci:", round(slope(inverse, "freivalds"), 3))
print("Nachylenie Freivaldsa LU:", round(slope(lu, "freivalds"), 3))
print("Nachylenie pelnej kontroli odwrotnosci:", round(slope(inverse, "classic"), 3))
print("Nachylenie pelnej kontroli LU:", round(slope(lu, "classic"), 3))
print("Freivalds szybszy od pelnej kontroli od n=", crossover(inverse))

for n in (256, 512, 1000, 2000):
    row = by_key[(n, "inverse_binet")]
    print(
        f"n={n} algorytm={row['time']:.4f}s "
        f"kontrola={row['classic']:.4f}s "
        f"freivalds={row['freivalds']:.4f}s "
        f"przyspieszenie={row['classic'] / row['freivalds']:.1f}x"
    )
