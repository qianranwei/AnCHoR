"""Reproduce paired ARI and NMI comparisons for the revised Figure 2.

Run with Python and NumPy/scikit-learn from any directory. The command writes
three CSVs beside this script under figure2_statistics (or --output-dir).
Use --wilcoxon for exact signed-rank tests at dataset/slice level. This mode
writes to figure2_wilcoxon and uses scipy.stats.rankdata.
"""

import argparse
import csv
from itertools import product
from pathlib import Path

import numpy as np
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score


RESULTS = Path(__file__).resolve().parents[1]
SC = RESULTS / "compare"
SP = RESULTS / "spatial_compare"
SC_FIGURE = SC / "anchor-radar-seed130-6d437535017e"
SP_FIGURE = SP / "neighbor_expression_fusion/dlpfc-neighbor-fusion-sensitivity-20261214-1b3e42cb"
METRICS = ("ARI", "NMI")
TOLERANCE = 1e-12


def read_csv(path, delimiter=","):
    with path.open(encoding="utf-8-sig", newline="") as source:
        return list(csv.DictReader(source, delimiter=delimiter))


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def present(value):
    return value is not None and value.strip().lower() not in {"", "na", "nan", "none"}


def figure_pairs(panel, anchor_path, id_column, labels_dir, means_path, expected_count):
    anchor_rows = read_csv(anchor_path)
    means_rows = read_csv(means_path)
    means = {row["method"]: row for row in means_rows}
    anchor_name = next(name for name in means if name.lower() == "anchor")
    methods = [name for name in means if name != anchor_name]
    expected_methods = 8 if panel == "2a" else 7
    datasets = {row[id_column] for row in anchor_rows}
    if len(datasets) != len(anchor_rows) or len(datasets) != expected_count:
        raise ValueError(f"Unexpected or duplicate dataset IDs in {anchor_path}")
    if len(methods) != expected_methods or len(means) != len(means_rows):
        raise ValueError(f"Unexpected or duplicate method names in {means_path}")

    pairs = []
    for anchor in anchor_rows:
        sample = anchor[id_column]
        if panel == "2a":
            labels_path = labels_dir / f"{sample}_labels.csv"
            block = "Quake" if sample.startswith("Quake_") else sample
        else:
            labels_path = labels_dir / f"s{sample}_labels.csv"
            metadata = read_csv(SP / "SpaGCN" / sample / "metadata.tsv", delimiter="\t")
            subjects = {spot["subject"] for spot in metadata}
            if len(subjects) != 1 or not present(next(iter(subjects))):
                raise ValueError(f"Expected exactly one donor for slice {sample}")
            block = subjects.pop()
        rows = [row for row in read_csv(labels_path) if present(row["truth"])]
        truth = [row["truth"] for row in rows]
        for method in methods:
            predicted = [row[method] for row in rows]
            if not truth or not all(map(present, predicted)):
                raise ValueError(f"Missing scored labels for {sample}, {method}")
            baseline_scores = (
                adjusted_rand_score(truth, predicted),
                normalized_mutual_info_score(truth, predicted, average_method="max"),
            )
            for metric, baseline_score in zip(METRICS, baseline_scores):
                anchor_score = float(anchor[metric])
                pairs.append({
                    "panel": panel, "dataset_or_slice": sample, "block": block,
                    "baseline": method, "metric": metric, "scored_observations": len(truth),
                    "anchor_seed": anchor.get(f"{metric}_seed", anchor.get("seed")),
                    "anchor_score": anchor_score, "baseline_score": baseline_score,
                    "difference": anchor_score - baseline_score,
                })

    # The plotted radar means use the same ARI and NMI as the boxplots.
    for metric in METRICS:
        plot_anchor_mean = float(means[anchor_name][metric])
        if not np.isclose(np.mean([float(row[metric]) for row in anchor_rows]),
                          plot_anchor_mean, atol=TOLERANCE, rtol=0):
            raise ValueError(f"AnCHoR {metric} differs from the archived figure")
        for method in methods:
            scores = [row["baseline_score"] for row in pairs
                      if row["metric"] == metric and row["baseline"] == method]
            if not np.isclose(np.mean(scores), float(means[method][metric]),
                              atol=TOLERANCE, rtol=0):
                raise ValueError(f"{method} {metric} differs from the archived figure")
    return pairs, methods


def sign_flip_p_value(values, signs):
    observed = abs(values.sum())
    permuted = np.abs(signs @ values)
    return np.mean(permuted >= observed - TOLERANCE)


def wilcoxon_signed_rank(values, signs):
    from scipy.stats import rankdata

    # Drop zero differences and give tied absolute differences average ranks.
    values = np.round(values, 12)
    nonzero = values != 0
    signed_ranks = rankdata(np.abs(values[nonzero])) * np.sign(values[nonzero])
    positive_rank_sum = signed_ranks[signed_ranks > 0].sum()
    negative_rank_sum = -signed_ranks[signed_ranks < 0].sum()
    return {
        "wilcoxon_w": min(positive_rank_sum, negative_rank_sum),
        "n_nonzero": int(nonzero.sum()),
        "p_exact_two_sided": sign_flip_p_value(signed_ranks, signs[:, nonzero]),
    }


def holm_adjust(p_values):
    order = np.argsort(p_values)
    adjusted = np.empty(len(order))
    running_max = 0
    for rank, index in enumerate(order):
        running_max = max(running_max, (len(order) - rank) * p_values[index])
        adjusted[index] = min(running_max, 1)
    return adjusted


def summarize(pairs, methods, analysis, use_blocks, wilcoxon=False):
    id_key = "block" if use_blocks else "dataset_or_slice"
    units = sorted({row[id_key] for row in pairs})
    signs = np.array(list(product((-1, 1), repeat=len(units))), dtype=np.int8)
    # Pointwise bootstrap intervals resample units only in the single-cell panels.
    draw = None if pairs[0]["panel"] == "2d" else np.random.default_rng(20261217).integers(
        len(units), size=(20_000, len(units)),
    )
    summary, unit_differences = [], []
    for metric in METRICS:
        for method in methods:
            subset = [row for row in pairs if row["metric"] == metric and row["baseline"] == method]
            differences = np.array([row["difference"] for row in subset])
            values = np.array([np.mean([row["difference"] for row in subset if row[id_key] == unit])
                               for unit in units])
            low, high = ("", "") if draw is None else np.quantile(
                values[draw].mean(axis=1), [0.025, 0.975],
            )
            test_result = (wilcoxon_signed_rank(values, signs) if wilcoxon
                           else {"p_exact_two_sided": sign_flip_p_value(values, signs)})
            summary.append({
                "panel": pairs[0]["panel"], "analysis": analysis, "metric": metric,
                "baseline": method, "n_pairs": len(subset), "n_test_units": len(units),
                "pair_wins": int((differences > TOLERANCE).sum()),
                "pair_ties": int((np.abs(differences) <= TOLERANCE).sum()),
                "pair_losses": int((differences < -TOLERANCE).sum()),
                "median_pair_difference": np.median(differences),
                "mean_test_unit_difference": values.mean(),
                "bootstrap_ci95_low": low, "bootstrap_ci95_high": high,
                "min_test_unit_difference": values.min(), "max_test_unit_difference": values.max(),
                **test_result,
            })
            for unit, value in zip(units, values):
                unit_differences.append({
                    "panel": pairs[0]["panel"], "analysis": analysis, "metric": metric,
                    "baseline": method, "unit": unit, "mean_paired_difference": value,
                })
    adjusted = holm_adjust([row["p_exact_two_sided"] for row in summary])
    for row, p_value in zip(summary, adjusted):
        row["p_holm"] = p_value
    return summary, unit_differences


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--wilcoxon", action="store_true", help="Test paired datasets and DLPFC slices")
    args = parser.parse_args()
    sc_pairs, sc_methods = figure_pairs(
        "2a", SC_FIGURE / "anchor_radar_seed130_dataset_metrics.csv", "dataset",
        SC / "method_labels", SC_FIGURE / "metrics_radar_updated_seed130_means.csv", 17,
    )
    sp_pairs, sp_methods = figure_pairs(
        "2d", SP_FIGURE / "metrics8_latest_best_seeds.csv", "slice",
        SP / "method_results", SP_FIGURE / "metrics_radar_latest_means.csv", 12,
    )
    if len({row["block"] for row in sp_pairs}) != 3:
        raise ValueError("Expected three DLPFC donors")
    sc_summary, sc_units = summarize(
        sc_pairs, sc_methods, "dataset", use_blocks=False, wilcoxon=args.wilcoxon,
    )
    if args.wilcoxon:
        sp_summary, sp_units = summarize(sp_pairs, sp_methods, "slice", use_blocks=False, wilcoxon=True)
        default_dir = SC / "figure2_wilcoxon"
    else:
        block_summary, block_units = summarize(sc_pairs, sc_methods, "Quake_grouped", use_blocks=True)
        sc_summary.extend(block_summary)
        sc_units.extend(block_units)
        sp_summary, sp_units = summarize(sp_pairs, sp_methods, "donor", use_blocks=True)
        default_dir = SC / "figure2_statistics"
    output_dir = args.output_dir or default_dir
    output_dir.mkdir(parents=True, exist_ok=True)
    write_csv(output_dir / "paired_scores.csv", sc_pairs + sp_pairs)
    write_csv(output_dir / "test_units.csv", sc_units + sp_units)
    write_csv(output_dir / "paired_tests.csv", sc_summary + sp_summary)


if __name__ == "__main__":
    main()
