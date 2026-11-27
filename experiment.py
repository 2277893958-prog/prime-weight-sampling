#!/usr/bin/env python3
"""Construct and verify the two prime-supported weight assignments."""
import argparse
import csv
from dataclasses import asdict, dataclass
from itertools import islice
from math import fsum, isclose, isqrt, log, log1p
from pathlib import Path


def primes_inclusive(lo, hi, base_primes, block_size=1 << 18):
    """Use primes up to sqrt(hi) to sieve the inclusive range [lo, hi]."""
    for start in range(max(2, lo), hi + 1, block_size):
        end = min(start + block_size - 1, hi)
        flags = bytearray(b"\x01") * (end - start + 1)
        for p in base_primes:
            if p * p > end:
                break
            first = max(p * p, ((start + p - 1) // p) * p)
            if first <= end:
                flags[first - start :: p] = b"\x00" * ((end - first) // p + 1)
        yield from (start + i for i, is_prime in enumerate(flags) if is_prime)


def base_primes_for(hi):
    limit = isqrt(hi)
    flags = bytearray(b"\x01") * (limit + 1)
    flags[:2] = b"\x00\x00"
    for p in range(2, isqrt(limit) + 1):
        if flags[p]:
            flags[p * p :: p] = b"\x00" * ((limit - p * p) // p + 1)
    return [i for i, is_prime in enumerate(flags) if is_prime]


def bands(j, k, mode, working_cap):
    """Return the band width and the two exact target moments as floats."""
    a, b, next_b = j**k, (j + 1)**k, (j + 2)**k
    d, next_d = (b - a) / a, (next_b - b) / b
    if mode == "moment_matched":
        total = log1p(d) / d
        right = (d - log1p(d)) / d**2
        return 0.5 / working_cap, total - right, right

    light = (2 - working_cap) / 2
    heavy = working_cap / 2
    left, next_left = (light, heavy) if j % 2 == 0 else (heavy, light)
    slope_step = (
        log1p(d) + chord_offset(next_d) - chord_offset(d)
    )
    right = (slope_step - next_d * next_left) / d
    width = left / working_cap
    return width, left, right


def chord_offset(d):
    return (1 + d) * log1p(d) / d


def band_weights(primes, a, b, width, left_target, right_target):
    d = (b - a) / a
    left, right = [], []
    for p in primes:
        t = (p - a) / (b - a)
        premium = log(p) / (d * p)
        if t <= width:
            left.append((p, t, premium))
        elif t >= 1 - width:
            right.append((p, t, premium))
    l_left = fsum((1 - t) * mass for _, t, mass in left)
    p_left = fsum(t * mass for _, t, mass in left)
    l_right = fsum((1 - t) * mass for _, t, mass in right)
    p_right = fsum(t * mass for _, t, mass in right)
    determinant = l_left * p_right - l_right * p_left
    if determinant <= 0:
        raise ValueError("Singular band moments; increase --start.")
    alpha = (left_target * p_right - l_right * right_target) / determinant
    beta = (l_left * right_target - left_target * p_left) / determinant
    measure = [
        (p, t, multiplier * mass)
        for band, multiplier in ((left, alpha), (right, beta))
        for p, t, mass in band
    ]
    return alpha, beta, measure


def profile(grid, measure, d):
    """Evaluate the normalized chord residual on a sorted grid."""
    total_right = fsum((1 - t) * mass for _, t, mass in measure)
    cumulative_left = cumulative_right = 0.0
    index = 0
    result = []
    for s in grid:
        while index < len(measure) and measure[index][1] <= s:
            _, t, mass = measure[index]
            cumulative_left += t * mass
            cumulative_right += (1 - t) * mass
            index += 1
        deficit = (1 - s) * cumulative_left + s * (total_right - cumulative_right)
        chord = s * (1 + d) * log1p(d) - (1 + s * d) * log1p(s * d)
        value = (chord / d**2 - deficit) / (1 + s * d)
        result.append(value if 0 < s < 1 else 0.0)
    return result


@dataclass
class Gap:
    model: str
    j: int
    start_x: int
    end_x: int
    primes: int
    band_width: float
    left_multiplier: float
    right_multiplier: float
    midpoint_normalized: float
    largest_grid_value: float
    grid_peak_location: float
    right_node_error: float


def save_plot(path, grid, sample, working_cap):
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(8, 4.8), layout="constrained")
    colors = {"moment_matched": "#9a472b", "exact_samples": "#2b608e"}
    labels = {"moment_matched": "Two matched moments", "exact_samples": "Exact samples"}
    for model, (row, values) in sample.items():
        color = colors[model]
        ax.plot(grid, values, color=color, linewidth=2.2, label=labels[model])
        target = (
            (1 - 1 / working_cap) / 8
            if model == "moment_matched"
            else (1 - (2 - working_cap) ** 2 / working_cap) / 8
        )
        ax.scatter([0.5], [target], color=color, marker="x", s=65, linewidths=1.5)
    ax.axhline(0, color="#353535", linewidth=0.65)
    ax.set(
        title=f"One even gap  ·  {row.start_x:,} to {row.end_x:,}",
        xlabel="Position within the gap",
        ylabel="Normalized residual",
        xlim=(0, 1),
    )
    ax.grid(alpha=0.22)
    handles, legend_labels = ax.get_legend_handles_labels()
    marker = ax.scatter([], [], marker="x", color="#353535", s=60)
    ax.legend(
        [*handles, marker],
        [*legend_labels, "Limiting midpoint at working cap"],
        loc="upper right",
        frameon=False,
    )
    fig.savefig(path, dpi=160)
    plt.close(fig)


def initial_prime_sums(primes):
    partial_mass, partial_harmonic = [], []
    while block := list(islice(primes, 1 << 15)):
        logs = [log(p) for p in block]
        partial_mass.append(fsum(logs))
        partial_harmonic.append(fsum(value / p for value, p in zip(logs, block)))
    return fsum(partial_mass), fsum(partial_harmonic)


def run(args):
    a0 = args.start**args.k
    base = base_primes_for((args.start + args.cells) ** args.k)
    theta, harmonic = initial_prime_sums(primes_inclusive(2, a0, base))
    models = ("moment_matched", "exact_samples")
    cumulative = {}
    constants = {}
    maximum_weights = []
    for model in models:
        d0 = ((args.start + 1) ** args.k - a0) / a0
        target_l = bands(args.start, args.k, model, args.working_cap)[1]
        initial_mass = (
            a0 if model == "moment_matched"
            else a0 * (chord_offset(d0) - d0 * target_l)
        )
        initial_multiplier = initial_mass / theta
        if not 0 <= initial_multiplier <= args.cap:
            raise ValueError("Initial multiplier exceeds the cap; increase --start.")
        initial_harmonic = initial_multiplier * harmonic
        cumulative[model] = (initial_mass, initial_harmonic)
        constants[model] = initial_harmonic - initial_mass / a0 - log(a0)
        maximum_weights.append(initial_multiplier)

    rows, sample = [], {}
    grid = [i / args.grid for i in range(args.grid + 1)]
    for j in range(args.start, args.start + args.cells):
        a, b = j**args.k, (j + 1)**args.k
        d = (b - a) / a
        primes = list(primes_inclusive(a + 1, b, base))
        for model in models:
            width, target_l, target_p = bands(j, args.k, model, args.working_cap)
            alpha, beta, measure = band_weights(primes, a, b, width, target_l, target_p)
            if not (0 <= alpha <= args.cap and 0 <= beta <= args.cap):
                raise ValueError(
                    f"Gap {j} ({model}) needs multipliers {alpha:.6g}, {beta:.6g}. "
                    "Increase --start or move --working-cap farther below the cap."
                )
            maximum_weights.extend((alpha, beta))
            left = fsum((1 - t) * mass for _, t, mass in measure)
            right = fsum(t * mass for _, t, mass in measure)
            if not all(
                isclose(value, expected, abs_tol=2e-12, rel_tol=0)
                for value, expected in ((left, target_l), (right, target_p))
            ):
                raise ArithmeticError(f"Incorrect band moments in gap {j} ({model}).")
            added_mass = d * fsum(p * mass for p, _, mass in measure)
            added_harmonic = d * fsum(mass for _, _, mass in measure)
            if model == "moment_matched" and not all((
                isclose(added_mass, b - a, abs_tol=1e-9, rel_tol=2e-12),
                isclose(added_harmonic, log1p(d), abs_tol=2e-12, rel_tol=0),
            )):
                raise ArithmeticError(f"Incorrect matched sums in gap {j}.")

            mass, harmonic = cumulative[model]
            mass += added_mass
            harmonic += added_harmonic
            cumulative[model] = (mass, harmonic)
            node_error = fsum((harmonic, -mass / b, -log(b), -constants[model]))
            if abs(node_error) > 2e-10:
                raise ArithmeticError(f"Nodal residual {node_error} in gap {j} ({model}).")

            values = profile(grid, measure, d)
            peak = max(range(len(values)), key=values.__getitem__)
            row = Gap(model, j, a, b, len(primes), width, alpha, beta,
                      values[args.grid // 2], values[peak], grid[peak], node_error)
            rows.append(row)
            if j % 2 == 0 and args.plot:
                sample[model] = (row, values)

    with args.output.open("w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(asdict(rows[0])))
        writer.writeheader()
        writer.writerows(map(asdict, rows))
    if args.plot:
        save_plot(args.plot, grid, sample, args.working_cap)
    print(f"Verified {len(rows)} gap assignments on actual primes.")
    print(f"Largest multiplier of log(p): {max(maximum_weights):.9f} / {args.cap:g}")
    print(f"Largest absolute nodal residual: {max(abs(r.right_node_error) for r in rows):.3g}")
    for model in models:
        print(f"Largest grid peak, {model}: "
              f"{max(r.largest_grid_value for r in rows if r.model == model):.9f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--k", type=int, default=5, help="sampling exponent")
    parser.add_argument("--start", type=int, default=40, help="first node index")
    parser.add_argument("--cells", type=int, default=12, help="number of consecutive gaps")
    parser.add_argument("--cap", type=float, default=2.0, help="maximum multiplier of log(p)")
    parser.add_argument("--working-cap", type=float, default=1.8, help="target band multiplier")
    parser.add_argument("--grid", type=int, default=200, help="even number of grid steps")
    parser.add_argument("--output", type=Path, default=Path("experiment.csv"))
    parser.add_argument("--plot", type=Path, help="optional plot path (requires matplotlib)")
    args = parser.parse_args()
    if args.k < 3 or args.start < 2 or args.cells < 1 or args.grid < 2 or args.grid % 2:
        parser.error("Use k >= 3, start >= 2, cells >= 1, and an even grid >= 2.")
    if not 1 < args.working_cap < min(args.cap, 2):
        parser.error("Use 1 < working-cap < min(cap, 2).")
    if args.plot and args.cells == 1 and args.start % 2:
        parser.error("The plot requires at least one even-indexed gap.")
    run(args)


if __name__ == "__main__":
    main()
