"""Run the stLearn stSME DLPFC benchmark on one or more Visium slices."""

import argparse
import csv
import importlib
import logging
import math
import os
import random
import shutil
import subprocess
import time
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score


HERE = Path(__file__).resolve().parent
LOG = logging.getLogger(__name__)
POSITION_COLUMNS = (
    "barcode", "in_tissue", "array_row", "array_col",
    "pxl_row_in_fullres", "pxl_col_in_fullres",
)


def read_visium_slice(slice_dir, st):
    import scanpy as sc

    count_path = slice_dir / "filtered_feature_bc_matrix.h5"
    if not count_path.is_file():
        count_path = slice_dir / f"{slice_dir.name}_filtered_feature_bc_matrix.h5"
    adata = sc.read_10x_h5(str(count_path))
    adata.var_names_make_unique()

    spatial_dir = slice_dir / "spatial"
    modern_positions = spatial_dir / "tissue_positions.csv"
    if modern_positions.is_file():
        positions = pd.read_csv(modern_positions, index_col="barcode", dtype={"barcode": str})
    else:
        positions = pd.read_csv(
            spatial_dir / "tissue_positions_list.csv", header=None,
            names=POSITION_COLUMNS, index_col="barcode", dtype={"barcode": str},
        )
    if not positions.index.is_unique or not adata.obs_names.is_unique:
        raise ValueError(f"{slice_dir.name}: duplicate count or position barcodes")
    positions = positions.reindex(adata.obs_names)
    if positions["in_tissue"].isna().any():
        raise ValueError(f"{slice_dir.name}: spatial positions are missing count barcodes")

    in_tissue = positions["in_tissue"].astype(int).eq(1)
    adata = adata[in_tissue.to_numpy()].copy()
    positions = positions.loc[in_tissue]
    adata.obs[["in_tissue", "array_row", "array_col"]] = positions[
        ["in_tissue", "array_row", "array_col"]
    ]
    # Scanpy and stLearn use full-resolution pixel coordinates for image tiling.
    adata.obsm["spatial"] = positions[
        ["pxl_col_in_fullres", "pxl_row_in_fullres"]
    ].to_numpy(dtype=float)
    if adata.n_obs == 0 or not np.isfinite(adata.obsm["spatial"]).all():
        raise ValueError(f"{slice_dir.name}: empty tissue or invalid spatial coordinates")

    metadata = pd.read_csv(slice_dir / "metadata.tsv", sep="\t", dtype="string")
    metadata = metadata.set_index("barcode")
    if not metadata.index.is_unique:
        raise ValueError(f"{slice_dir.name}: duplicate barcodes in metadata.tsv")
    truth = metadata["layer_guess"].reindex(adata.obs_names).str.strip()
    truth = truth.mask(truth.str.lower().isin({"", "na", "nan"}))

    adata = st.io.attach_spatial(
        adata,
        spatial_dir,
        library_id=slice_dir.name,
        use_quality="hires",
    )
    adata = st.convert_scanpy(adata, use_quality="hires")
    return adata, truth


def run_slice(st, slice_dir, output_dir, args):
    random.seed(args.seed)
    np.random.seed(args.seed)
    adata, truth = read_visium_slice(slice_dir, st)
    q = truth.nunique() if args.n_clusters is None else args.n_clusters
    if not 2 <= q < adata.n_obs:
        raise ValueError(f"{slice_dir.name}: invalid q={q} for {adata.n_obs} tissue spots")
    start = time.perf_counter()
    st.pp.filter_genes(adata, min_cells=1)
    if min(adata.n_obs, adata.n_vars) <= args.n_comps or adata.n_obs <= 50:
        raise ValueError(f"{slice_dir.name}: insufficient spots/genes for requested PCA dimensions")
    st.pp.normalize_total(adata)
    st.pp.log1p(adata)

    # stSME uses morphology and expression similarity in the default all-weights graph.
    tile_dir = output_dir / "tiles" / slice_dir.name
    tile_dir.mkdir(parents=True, exist_ok=True)
    st.pp.tiling(adata, out_path=tile_dir, verbose=False)
    st.pp.extract_feature(
        adata,
        cnn_base="resnet50",
        n_components=50,
        seeds=args.seed,
        verbose=False,
    )
    st.em.run_pca(adata, n_comps=args.n_comps)

    sme = adata.copy()
    st.spatial.sme.sme_normalize(
        sme,
        use_data="raw",
        weights=args.sme_weights,
        platform="Visium",
    )
    sme.X = sme.obsm["raw_SME_normalized"].copy()
    st.pp.scale(sme)
    st.em.run_pca(sme, n_comps=args.n_comps)

    st.tl.clustering.kmeans(
        sme,
        n_clusters=q,
        use_data="X_pca",
        n_init=args.n_init,
        random_state=args.seed,
        key_added="X_pca_kmeans",
    )
    elapsed = time.perf_counter() - start

    clusters = pd.Series(
        sme.obs["X_pca_kmeans"].astype(str).to_numpy(),
        index=sme.obs_names,
        name="X_pca_kmeans",
    )
    labels = pd.DataFrame(
        {
            "barcode": sme.obs_names,
            "cluster": clusters.to_numpy(),
            "ground_truth": truth.reindex(sme.obs_names).to_numpy(),
        }
    )
    scored = labels.dropna(subset=["ground_truth"])
    metrics = {
        "slice": slice_dir.name,
        "method": "stLearn",
        "workflow": "stSME",
        "seed": args.seed,
        "q": q,
        "spots": int(sme.n_obs),
        "scored_spots": int(len(scored)),
        "predicted_clusters": int(clusters.nunique()),
        "genes": int(sme.n_vars),
        "n_comps": args.n_comps,
        "sme_weights": args.sme_weights,
        "n_init": args.n_init,
        "ARI": float(adjusted_rand_score(scored.ground_truth, scored.cluster))
        if len(scored) >= 2 else math.nan,
        "NMI": float(normalized_mutual_info_score(
            scored.ground_truth, scored.cluster, average_method="max",
        )) if len(scored) >= 2 else math.nan,
        "elapsed_s": elapsed,
    }

    obs = sme.obs.copy()
    obs["ground_truth"] = truth.reindex(sme.obs_names)
    obs["X_pca_kmeans"] = clusters
    (output_dir / slice_dir.name).mkdir(parents=True, exist_ok=True)
    obs.to_csv(output_dir / slice_dir.name / "metadata.tsv", sep="\t", index=True)
    pd.DataFrame(sme.obsm["X_pca"], index=sme.obs_names).to_csv(
        output_dir / slice_dir.name / "PCs.tsv", sep="\t", index=True,
    )
    labels.to_csv(output_dir / f"{slice_dir.name}_cluster.csv", index=False)
    return clusters, labels, metrics


def main(argv=None):
    parser = argparse.ArgumentParser(prog=Path(__file__).name, description=__doc__)
    parser.add_argument("slices", nargs="*", help="Slice IDs; default: all DLPFC subdirectories")
    parser.add_argument("--data-dir", type=Path, default=Path(os.environ.get("DLPFC_DATA_DIR", "E:/Data/stRNA/DLPFC")))
    parser.add_argument("--output-dir", type=Path, default=HERE / "benchmark")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--rscript", default="Rscript", help="Rscript executable used to export label_list.rds")
    parser.add_argument("--n-clusters", type=int, help="Default: distinct non-missing layer_guess values per slice")
    parser.add_argument("--n-comps", type=int, default=15, help="PCA components supplied to K-means; default matches the historical PCs.tsv")
    parser.add_argument("--n-init", type=int, default=10)
    parser.add_argument(
        "--sme-weights",
        choices=("weights_matrix_all", "weights_matrix_pd_md", "weights_matrix_pd_gd", "weights_matrix_gd_md", "gene_expression_correlation", "physical_distance", "morphological_distance"),
        default="weights_matrix_all",
    )
    parser.add_argument("--overwrite", action="store_true", help="Allow replacing outputs from a prior run")
    args = parser.parse_args(argv)

    if not args.data_dir.is_dir():
        parser.error(f"DLPFC data directory not found: {args.data_dir}")
    if not 0 <= args.seed < 2**31 - 1 or args.n_comps < 2 or args.n_init < 1:
        parser.error("--seed must be non-negative, --n-comps at least 2 and --n-init positive")
    if args.n_clusters is not None and args.n_clusters < 2:
        parser.error("--n-clusters must be at least 2")
    slices = args.slices or sorted(p.name for p in args.data_dir.iterdir() if p.is_dir())
    if not slices or len(set(slices)) != len(slices) or any(
        not s.isascii() or not s.isdigit() or not (args.data_dir / s).is_dir() for s in slices
    ):
        parser.error("provide unique numeric slice IDs that exist under --data-dir")
    expected = [args.output_dir / s / "metadata.tsv" for s in slices]
    expected += [args.output_dir / f"{s}_cluster.csv" for s in slices]
    expected += [args.output_dir / "metrics.csv", args.output_dir / "label_list.rds"]
    if not args.overwrite and any(path.exists() for path in expected):
        parser.error("output already exists; use another --output-dir or pass --overwrite")
    rscript = shutil.which(args.rscript)
    if rscript is None:
        parser.error("Rscript not found; supply its path via --rscript")

    try:
        st = importlib.import_module("stlearn")
    except ImportError as error:
        parser.error(f"could not import stlearn: {error}; see README_benchmark.md for setup")

    # Keep numerical libraries and K-means initialization reproducible.
    random.seed(args.seed)
    np.random.seed(args.seed)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    label_list = {}
    rows = []
    for slice_id in slices:
        LOG.info("Processing %s", slice_id)
        clusters, _, metrics = run_slice(
            st, args.data_dir / slice_id, args.output_dir, args,
        )
        label_list[slice_id] = clusters
        rows.append(metrics)
        LOG.info(
            "%s: q=%d, ARI=%.4f, NMI=%.4f",
            slice_id, metrics["q"], metrics["ARI"], metrics["NMI"],
        )

    pd.DataFrame(rows).to_csv(args.output_dir / "metrics.csv", index=False)
    with (args.output_dir / "label_list.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["slice", "barcode", "cluster"])
        for slice_id, clusters in label_list.items():
            writer.writerows((slice_id, barcode, cluster) for barcode, cluster in clusters.items())
    subprocess.run(
        [rscript, "--vanilla", str(HERE / "benchmark_helpers.R"),
         str(args.data_dir.resolve()), str(args.output_dir.resolve()), *slices],
        check=True,
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    main()
