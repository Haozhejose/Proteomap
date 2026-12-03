"""Recalculate correlations and redraw selected Figure 3 and 4 panels."""

import argparse
import csv
from collections import defaultdict
from decimal import Decimal
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import linregress, pearsonr


HERE = Path(__file__).resolve().parent


def load_rows(filename):
    with (HERE / filename).open(newline="", encoding="utf-8") as source:
        return list(csv.DictReader(source))


def check_displayed(value, displayed, label):
    rounded = Decimal(displayed)
    half_unit = Decimal(5).scaleb(rounded.as_tuple().exponent - 1)
    if abs(Decimal(str(value)) - rounded) > half_unit:
        raise ValueError(f"{label} is {value:.8g}. The figure reports {displayed}.")


def write_csv(path, header, rows):
    with path.open("w", newline="", encoding="utf-8") as output:
        writer = csv.writer(output)
        writer.writerow(header)
        writer.writerows(rows)


def draw_scatter(path, panel, dataset, x, y, r, p_value):
    fig, ax = plt.subplots(figsize=(4.5, 3.6), layout="constrained")
    is_abundance = panel == "3e"
    ax.scatter(x, y, color="#c54250" if is_abundance else "#3778a8", s=15,
               alpha=0.4 if is_abundance else 0.85, linewidths=0)
    fit = linregress(x, y)
    limits = (min(x), max(x))
    ax.plot(limits, [fit.intercept + fit.slope * value for value in limits],
            color="#485460", linewidth=1)
    ax.set_xlabel("MRC2 abundance" if is_abundance else "Predicted score (rank)")
    ax.set_ylabel("Relative mTP" if is_abundance else "Observed value (rank)")
    ax.set_title(f"Figure {panel}, {dataset}", loc="left")
    effect = f"Pearson r = {r:.3f}" if is_abundance else f"Pearson r² = {r * r:.3f}"
    ax.text(0.03, 0.97, f"{effect}\nP = {p_value:.3g}",
            transform=ax.transAxes, va="top", ha="left")
    ax.spines[["right", "top"]].set_visible(False)
    fig.savefig(path)
    plt.close(fig)


def draw_benchmark(path, panel, rows):
    fig, ax = plt.subplots(figsize=(5.3, 3.7), layout="constrained")
    models = list(dict.fromkeys(row["model"] for row in rows))
    features = list(dict.fromkeys(row["features"] for row in rows))
    points = ax.scatter(
        [models.index(row["model"]) for row in rows],
        [features.index(row["features"]) for row in rows],
        s=[12 + 155 * float(row["pearson_r_squared"]) for row in rows],
        c=[float(row["neg_log10_p"]) for row in rows],
        cmap="coolwarm", vmin=0, linewidths=0,
    )
    ax.set_xticks(range(len(models)), models, rotation=45, ha="right")
    ax.set_yticks(range(len(features)), features)
    ax.set_xlabel("Model")
    ax.set_ylabel("Features")
    ax.set_title(f"Figure {panel}, model performance", loc="left")
    fig.colorbar(points, ax=ax, label="−log₁₀(P)")
    sizes = (0.1, 0.4, 0.7)
    handles = [ax.scatter([], [], s=12 + 155 * size, color="#8b939b") for size in sizes]
    ax.legend(handles, [f"{size:.1f}" for size in sizes], title="Pearson r²",
              loc="lower center", bbox_to_anchor=(0.5, -0.44), ncols=3, frameon=False)
    fig.savefig(path)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("figure-review-output"))
    output = parser.parse_args().output

    points = defaultdict(list)
    for row in load_rows("plot_points.csv"):
        key = (row["panel"], row["dataset"])
        points[key].append((float(row["x"]), float(row["y"])))

    displayed = {
        (row["panel"], row["dataset"], row["comparison"], row["metric"]): row["displayed_value"]
        for row in load_rows("reported_metrics.csv")
    }

    results = []
    rank_errors = []
    for (panel, dataset), pairs in sorted(points.items()):
        x, y = zip(*pairs)
        r, p_value = pearsonr(x, y)
        comparison = "MRC2 vs relative mTP" if panel == "3e" else "Mor+PC/LR"
        for metric, value in (("pearson_r", r), ("pearson_r_squared", r * r), ("p_value", p_value)):
            expected = displayed.get((panel, dataset, comparison, metric))
            if expected is not None:
                check_displayed(value, expected, f"Figure {panel} {dataset} {metric}")
        if panel != "3e":
            ranks = list(range(1, len(pairs) + 1))
            if sorted(x) != ranks or sorted(y) != ranks:
                raise ValueError(f"Figure {panel} {dataset} must contain two sets of unique ranks.")
            rank_errors.extend((panel, dataset, int(a), int(b), int(abs(a - b))) for a, b in pairs)
        results.append((panel, dataset, len(pairs), r, r * r, p_value))

    output.mkdir(parents=True, exist_ok=True)
    for panel, dataset, _, r, _, p_value in results:
        x, y = zip(*points[panel, dataset])
        draw_scatter(output / f"figure-{panel}-{dataset.lower()}.svg", panel, dataset, x, y, r, p_value)
    benchmarks = defaultdict(list)
    for row in load_rows("model_benchmarks.csv"):
        if row["pearson_r_squared"]:
            benchmarks[row["panel"]].append(row)
    for panel, rows in sorted(benchmarks.items()):
        draw_benchmark(output / f"figure-{panel}.svg", panel, rows)
    write_csv(output / "correlations.csv",
              ("panel", "dataset", "n", "pearson_r", "pearson_r_squared", "p_value"), results)
    write_csv(output / "rank_errors.csv",
              ("panel", "dataset", "predicted_rank", "observed_rank", "absolute_error"), rank_errors)


if __name__ == "__main__":
    main()
