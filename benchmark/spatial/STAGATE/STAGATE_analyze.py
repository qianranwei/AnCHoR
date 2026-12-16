"""Benchmark STAGATE on DLPFC Visium slices; see README.md for setup."""

import argparse
import importlib
import logging
import math
import os
import shutil
import subprocess
import time
from io import StringIO
from pathlib import Path


HERE = Path(__file__).resolve().parent
LOG = logging.getLogger(__name__)
POSITION_COLUMNS = (
    "barcode", "in_tissue", "array_row", "array_col",
    "pxl_row_in_fullres", "pxl_col_in_fullres",
)


def read_visium_slice(slice_dir):
    import numpy as np
    import pandas as pd
    import scanpy as sc

    count_file = slice_dir / "filtered_feature_bc_matrix.h5"
    if not count_file.is_file():
        count_file = slice_dir / f"{slice_dir.name}_filtered_feature_bc_matrix.h5"
    adata = sc.read_10x_h5(str(count_file))
    adata.var_names_make_unique()

    spatial_dir = slice_dir / "spatial"
    positions_path = spatial_dir / "tissue_positions.csv"
    if positions_path.is_file():
        positions = pd.read_csv(positions_path, index_col="barcode", dtype={"barcode": str})
    else:
        positions = pd.read_csv(
            spatial_dir / "tissue_positions_list.csv", header=None,
            names=POSITION_COLUMNS, index_col="barcode", dtype={"barcode": str},
        )
    if not adata.obs_names.is_unique or not positions.index.is_unique:
        raise ValueError(f"{slice_dir.name}: duplicate count or position barcodes")
    positions = positions.reindex(adata.obs_names)
    if not positions["in_tissue"].isin([0, 1]).all():
        raise ValueError(f"{slice_dir.name}: count barcodes lack valid in_tissue values")
    in_tissue = positions["in_tissue"].eq(1)
    adata = adata[in_tissue.to_numpy()].copy()
    # Match Scanpy's Visium convention: x/y in full-resolution image pixels.
    xy = positions.loc[in_tissue, ["pxl_col_in_fullres", "pxl_row_in_fullres"]]
    adata.obsm["spatial"] = xy.to_numpy(dtype=float)
    if adata.n_obs == 0 or not np.isfinite(adata.obsm["spatial"]).all():
        raise ValueError(f"{slice_dir.name}: no tissue spots or invalid pixel coordinates")

    # Project TSVs can have an unnamed leading R row-name field. Let pandas
    # infer that field before explicitly setting the named barcode column.
    metadata = pd.read_csv(
        slice_dir / "metadata.tsv", sep="\t", dtype="string",
    ).set_index("barcode")
    if metadata.index.hasnans or not metadata.index.is_unique:
        raise ValueError(f"{slice_dir.name}: missing or duplicate metadata barcodes")
    truth = metadata["layer_guess"].reindex(adata.obs_names).str.strip()
    truth = truth.mask(truth.str.lower().isin({"", "na", "nan"}))
    return adata, truth


def run_r(rscript, *args, input_text=None):
    result = subprocess.run(
        [rscript, "--vanilla", str(HERE / "STAGATE_helpers.R"), *map(str, args)],
        input=input_text, capture_output=True, text=True, encoding="utf-8",
    )
    if result.returncode:
        raise RuntimeError(f"R command {args[0]} failed: {result.stderr.strip()}")
    return result.stdout


def run_slice(stagate, rscript, slice_dir, args, device):
    import numpy as np
    import pandas as pd
    import scanpy as sc
    from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score

    adata, truth = read_visium_slice(slice_dir)
    q = truth.nunique() if args.n_clusters is None else args.n_clusters
    if not 2 <= q < adata.n_obs:
        raise ValueError(f"{slice_dir.name}: invalid q={q} for {adata.n_obs} tissue spots")

    start = time.perf_counter()
    sc.pp.highly_variable_genes(
        adata, flavor="seurat_v3", n_top_genes=min(args.hvg, adata.n_vars),
    )
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    stagate.Cal_Spatial_Net(adata, rad_cutoff=args.radius)
    edges = len(adata.uns["Spatial_Net"])
    if edges == 0:
        raise ValueError(f"{slice_dir.name}: no spatial edges at radius {args.radius}")

    train_options = {"n_epochs": args.epochs, "random_seed": args.seed}
    if args.backend == "pyg":
        train_options["device"] = device
    else:
        train_options["alpha"] = 0
    adata = stagate.train_STAGATE(adata, **train_options)
    embedding = adata.obsm["STAGATE"]
    if not np.isfinite(embedding).all():
        raise ValueError(f"{slice_dir.name}: STAGATE returned non-finite embeddings")

    # Same EEE model as the tutorial's mclust_R, without the legacy rpy2 bridge.
    embedding_csv = pd.DataFrame(embedding, index=adata.obs_names).to_csv(index_label="barcode")
    try:
        cluster_csv = run_r(rscript, "cluster", q, args.seed, input_text=embedding_csv)
    except RuntimeError as error:
        raise RuntimeError(f"{slice_dir.name}: {error}") from error
    clusters = pd.read_csv(StringIO(cluster_csv), index_col="barcode")["cluster"]
    if not clusters.index.equals(adata.obs_names) or clusters.isna().any():
        raise ValueError(f"{slice_dir.name}: mclust returned incomplete or misaligned labels")
    elapsed = time.perf_counter() - start

    labels = clusters.to_frame().assign(ground_truth=truth)
    scored = labels.dropna(subset=["ground_truth"])
    metrics = {
        "slice": slice_dir.name,
        "method": "STAGATE",
        "backend": args.backend,
        "device": str(device) if device is not None else "tensorflow-auto",
        "seed": args.seed,
        "q": q,
        "spots": adata.n_obs,
        "scored_spots": len(scored),
        "predicted_clusters": clusters.nunique(),
        "hvg": int(adata.var["highly_variable"].sum()),
        "radius_px": args.radius,
        "mean_spatial_neighbors": edges / adata.n_obs,
        "epochs": args.epochs,
        "ARI": adjusted_rand_score(scored.ground_truth, scored.cluster) if len(scored) >= 2 else math.nan,
        "NMI": normalized_mutual_info_score(
            scored.ground_truth, scored.cluster, average_method="max",
        ) if len(scored) >= 2 else math.nan,
        "elapsed_s": elapsed,
    }
    return labels, metrics


def main(argv=None):
    parser = argparse.ArgumentParser(prog=Path(__file__).name, description=__doc__)
    parser.add_argument("slices", nargs="*", help="Slice IDs; default: all DLPFC subdirectories")
    parser.add_argument("--data-dir", type=Path, default=Path(os.environ.get("DLPFC_DATA_DIR", "E:/Data/stRNA/DLPFC")))
    parser.add_argument("--output-dir", type=Path, default=HERE / "benchmark")
    parser.add_argument("--backend", choices=("pyg", "tensorflow"), default="pyg")
    parser.add_argument("--device", help="PyG device, e.g. cpu or cuda:0 (default: auto)")
    parser.add_argument("--rscript", default="Rscript", help="Rscript executable name or path")
    parser.add_argument("--seed", type=int, default=2020)
    parser.add_argument("--n-clusters", type=int, help="Default: distinct non-missing layer_guess values per slice")
    parser.add_argument("--hvg", type=int, default=3000)
    parser.add_argument("--radius", type=float, default=150)
    parser.add_argument("--epochs", type=int, default=500)
    parser.add_argument("--overwrite", action="store_true", help="Allow replacing benchmark outputs")
    args = parser.parse_args(argv)

    if not args.data_dir.is_dir():
        parser.error(f"data directory not found: {args.data_dir}")
    if args.epochs < 1 or args.hvg < 1 or not (math.isfinite(args.radius) and args.radius > 0):
        parser.error("--epochs, --hvg and --radius must be positive")
    if not 0 <= args.seed < 2**31 - 1:
        parser.error("--seed must be between 0 and 2147483646")
    if args.n_clusters is not None and args.n_clusters < 2:
        parser.error("--n-clusters must be at least 2")
    if args.device and args.backend != "pyg":
        parser.error("--device is only supported by the PyG backend")
    slices = args.slices or sorted(p.name for p in args.data_dir.iterdir() if p.is_dir())
    if not slices or len(set(slices)) != len(slices) or any(
        not s.isascii() or not s.isdigit() or not (args.data_dir / s).is_dir() for s in slices
    ):
        parser.error("provide unique numeric slice IDs that exist under --data-dir")
    destinations = [args.output_dir / f"{s}_cluster.csv" for s in slices]
    destinations += [args.output_dir / name for name in ("metrics.csv", "label_list.rds")]
    if not args.overwrite and any(path.exists() for path in destinations):
        parser.error("output already exists; choose a different --output-dir or pass --overwrite")
    rscript = shutil.which(args.rscript)
    if rscript is None:
        parser.error("Rscript not found; supply its path via --rscript")

    import pandas as pd

    module = "STAGATE_pyG" if args.backend == "pyg" else "STAGATE"
    device = None
    try:
        stagate = importlib.import_module(module)
        if args.backend == "pyg":
            import torch

            device = torch.device(args.device or ("cuda:0" if torch.cuda.is_available() else "cpu"))
            if device.type == "cuda" and not torch.cuda.is_available():
                parser.error("CUDA is unavailable; use --device cpu")
    except ImportError as error:
        parser.error(f"could not import {module}: {error}; see STAGATE/README.md")
    run_r(rscript, "check")

    args.output_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for slice_id, path in zip(slices, destinations):
        LOG.info("Processing %s (%s)", slice_id, args.backend)
        labels, metrics = run_slice(stagate, rscript, args.data_dir / slice_id, args, device)
        labels.to_csv(path, index_label="barcode")
        rows.append(metrics)
        LOG.info("%s: q=%d, ARI=%.4f, NMI=%.4f", slice_id, metrics["q"], metrics["ARI"], metrics["NMI"])
    run_r(rscript, "labels", args.data_dir.resolve(), args.output_dir.resolve(), *slices)
    pd.DataFrame(rows).to_csv(args.output_dir / "metrics.csv", index=False)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    main()
