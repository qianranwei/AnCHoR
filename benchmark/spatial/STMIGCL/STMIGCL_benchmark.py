"""Run the official STMIGCL DLPFC workflow across Visium slices."""

from __future__ import annotations

import argparse
import csv
import importlib
import logging
import math
import os
import random
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score


HERE = Path(__file__).resolve().parent
LOG = logging.getLogger("STMIGCL_benchmark")


def load_official_modules(repo_dir: Path):
    """Import upstream modules without letting args.py consume benchmark CLI args."""
    repo_dir = repo_dir.resolve()
    if not (repo_dir / "train.py").is_file() or not (repo_dir / "utils.py").is_file():
        raise FileNotFoundError(
            f"{repo_dir} must be the official STMIGCL repository containing train.py and utils.py"
        )
    sys.path.insert(0, str(repo_dir))
    try:
        official_args = importlib.import_module("args")
        original_argv = sys.argv
        try:
            sys.argv = [original_argv[0]]
            args = official_args.init_args()
        finally:
            sys.argv = original_argv
        train_module = importlib.import_module("train")
        utils_module = importlib.import_module("utils")
    finally:
        sys.path.remove(str(repo_dir))
    return args, train_module.train, utils_module.setup_seed, utils_module.load_data


def run_slice(slice_id, args, train, setup_seed, load_data, output_dir, seed):
    args.seed = seed
    args.dataset = "DLPFC"
    args.slice = slice_id
    args.n_cluster = None
    setup_seed(args)
    adata = load_data(args)

    if "Ground Truth" not in adata.obs:
        raise KeyError(f"{slice_id}: STMIGCL input has no 'Ground Truth' observation column")
    truth = adata.obs["Ground Truth"].astype("string").str.strip()
    truth = truth.mask(truth.str.lower().isin({"", "na", "nan", "none"}))
    truth = truth.reindex(adata.obs_names)
    valid = truth.notna()
    n_clusters = int(truth.loc[valid].nunique())
    if n_clusters < 2:
        raise ValueError(f"{slice_id}: need at least two non-missing ground-truth clusters")
    args.n_cluster = n_clusters

    start = time.perf_counter()
    result = train(args, adata)
    elapsed = time.perf_counter() - start
    predicted = result.obs["pred"].astype("string").reindex(result.obs_names)
    scored = valid.reindex(result.obs_names).fillna(False) & predicted.notna()
    if int(scored.sum()) < 2:
        ari = nmi = math.nan
    else:
        y_true = truth.reindex(result.obs_names).loc[scored].astype(str)
        y_pred = predicted.loc[scored].astype(str)
        ari = float(adjusted_rand_score(y_true, y_pred))
        nmi = float(normalized_mutual_info_score(y_true, y_pred, average_method="max"))

    output_dir.mkdir(parents=True, exist_ok=True)
    labels = pd.DataFrame({
        "spot": result.obs_names.astype(str),
        "pred": predicted.astype(str).to_numpy(),
        "ground_truth": truth.reindex(result.obs_names).astype("string").to_numpy(),
    })
    labels.to_csv(output_dir / f"{slice_id}.csv", index=False)
    pd.DataFrame(
        np.asarray(result.obsm["STMIGCL"]), index=result.obs_names
    ).to_csv(output_dir / f"{slice_id}_embedding.csv", index_label="spot")
    metrics = {
        "slice": slice_id,
        "method": "STMIGCL",
        "seed": seed,
        "q": n_clusters,
        "spots": int(result.n_obs),
        "scored_spots": int(scored.sum()),
        "predicted_clusters": int(predicted.nunique()),
        "nemb": args.nemb,
        "k": args.k,
        "radius": args.radius,
        "max_epochs": args.max_epochs,
        "ARI": ari,
        "NMI": nmi,
        "elapsed_s": elapsed,
    }
    return predicted, metrics


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("slices", nargs="*", help="DLPFC slice IDs; default: all official DLPFC slices")
    parser.add_argument(
        "--repo-dir", type=Path,
        default=Path(os.environ.get("STMIGCL_REPO", HERE / "upstream")),
        help="Path to cloned official YuBinLab-QUST/STMIGCL repository",
    )
    parser.add_argument("--output-dir", type=Path, default=HERE / "benchmark")
    parser.add_argument("--seed", type=int, default=3)
    parser.add_argument("--device", choices=("auto", "cpu", "cuda"), default="auto")
    parser.add_argument("--overwrite", action="store_true")
    cli = parser.parse_args(argv)
    if cli.seed < 0:
        parser.error("--seed must be non-negative")

    if not cli.repo_dir.is_dir():
        parser.error(
            f"STMIGCL source not found at {cli.repo_dir}; clone https://github.com/YuBinLab-QUST/STMIGCL "
            "there or provide --repo-dir"
        )
    try:
        import torch
    except ImportError as error:
        parser.error(f"PyTorch is required by STMIGCL: {error}")
    args, train, setup_seed, load_data = load_official_modules(cli.repo_dir)
    args.seed = cli.seed
    if cli.device == "cpu":
        args.cuda = False
        args.device = torch.device("cpu")
    elif cli.device == "cuda":
        if not torch.cuda.is_available():
            parser.error("--device cuda requested, but CUDA is unavailable")
        args.cuda = True
        args.device = torch.device("cuda")

    # The upstream loader uses dataset/slice to select its bundled data.
    data_root = cli.repo_dir / "data" / "DLPFC"
    if not data_root.is_dir():
        data_root = cli.repo_dir / "DLPFC"
    available = sorted(p.stem for p in data_root.glob("*.h5ad"))
    slices = cli.slices or available
    if not slices:
        parser.error(
            f"No DLPFC slices found under {data_root}. Follow the official DLPFC notebook's data download/setup."
        )
    if len(set(slices)) != len(slices) or (available and any(s not in available for s in slices)):
        parser.error(f"slice IDs must be unique and available; found: {available}")
    if not cli.overwrite and any((cli.output_dir / f"{s}.csv").exists() for s in slices):
        parser.error("slice output exists; choose another --output-dir or pass --overwrite")

    random.seed(cli.seed)
    np.random.seed(cli.seed)
    cli.output_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    labels_by_slice = {}
    for slice_id in slices:
        LOG.info("Processing %s (seed=%d)", slice_id, cli.seed)
        labels, metrics = run_slice(
            slice_id, args, train, setup_seed, load_data, cli.output_dir, cli.seed,
        )
        labels_by_slice[slice_id] = labels
        rows.append(metrics)
        LOG.info("%s: q=%d ARI=%.4f NMI=%.4f", slice_id, metrics["q"], metrics["ARI"], metrics["NMI"])

    pd.DataFrame(rows).to_csv(cli.output_dir / "metrics.csv", index=False)
    with (cli.output_dir / "label_list.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["slice", "spot", "cluster"])
        for slice_id, labels in labels_by_slice.items():
            writer.writerows((slice_id, spot, cluster) for spot, cluster in labels.items())


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    main()
