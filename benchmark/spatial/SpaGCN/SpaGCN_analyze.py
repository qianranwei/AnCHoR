"""Run the SpaGCN Visium workflow for one or more DLPFC slices.

Example from the project root:
    python results/spatial_compare/SpaGCN/SpaGCN_analyze.py 151507

With no slice IDs, all immediate subdirectories of DLPFC_DATA_DIR are processed.
SpaGCN_SOURCE_DIR can point to a source checkout containing SpaGCN_package/SpaGCN.
"""

import argparse
import csv
import json
import os
import random
import sys
import time
from pathlib import Path

import cv2
import numpy as np
import pandas as pd
import scanpy as sc
import torch


def load_spagcn(source_dir):
    source_dir = Path(source_dir).expanduser().resolve()
    package_parent = source_dir / "SpaGCN_package"
    if not (package_parent / "SpaGCN").is_dir():
        package_parent = source_dir
    if not (package_parent / "SpaGCN").is_dir():
        raise FileNotFoundError(
            f"Could not find SpaGCN_package/SpaGCN under {source_dir}"
        )
    sys.path.insert(0, str(package_parent))
    import SpaGCN as spg

    return spg


def read_visium_slice(data_dir, slice_id):
    slice_dir = data_dir / slice_id
    count_path = slice_dir / "filtered_feature_bc_matrix.h5"
    metadata_path = slice_dir / "metadata.tsv"
    spatial_dir = slice_dir / "spatial"
    positions_path = spatial_dir / "tissue_positions_list.csv"
    image_path = spatial_dir / "tissue_hires_image.png"

    for path in (count_path, metadata_path, positions_path, image_path):
        if not path.is_file():
            raise FileNotFoundError(f"{slice_id}: missing required file {path}")

    metadata = pd.read_csv(metadata_path, sep="\t", index_col=0)
    if "barcode" not in metadata.columns:
        raise ValueError(f"{slice_id}: metadata.tsv must contain a barcode column")
    metadata.index = metadata["barcode"].astype(str)
    if metadata.index.has_duplicates:
        raise ValueError(f"{slice_id}: duplicate barcodes in metadata.tsv")

    adata = sc.read_10x_h5(str(count_path))
    adata.var_names_make_unique()
    if adata.obs_names.has_duplicates:
        raise ValueError(f"{slice_id}: duplicate barcodes in the count matrix")

    positions = pd.read_csv(positions_path, header=None, index_col=0)
    positions.index = positions.index.astype(str)
    positions = positions.reindex(adata.obs_names)
    if positions.isna().any().any():
        raise ValueError(f"{slice_id}: spatial positions do not match count barcodes")

    # Space Ranger columns are barcode, in_tissue, array_row, array_col,
    # pxl_col_in_fullres, pxl_row_in_fullres.
    in_tissue = positions.iloc[:, 0].astype(int).to_numpy() == 1
    adata = adata[in_tissue].copy()
    positions = positions.loc[adata.obs_names]
    adata.obs["x_array"] = positions.iloc[:, 2].astype(float).to_numpy()
    adata.obs["y_array"] = positions.iloc[:, 3].astype(float).to_numpy()

    # Follow the tutorial's x_pixel/y_pixel convention for SpaGCN's image lookup.
    adata.obs["x_pixel"] = positions.iloc[:, 4].astype(float).to_numpy()
    adata.obs["y_pixel"] = positions.iloc[:, 5].astype(float).to_numpy()

    if not adata.obs_names.isin(metadata.index).all():
        raise ValueError(f"{slice_id}: metadata.tsv is missing tissue spot barcodes")
    metadata = metadata.loc[adata.obs_names]
    if not {"layer_guess"}.issubset(metadata.columns):
        raise ValueError(f"{slice_id}: metadata.tsv must contain layer_guess")
    adata.obs["layer_guess"] = metadata["layer_guess"].to_numpy()

    scale_path = spatial_dir / "scalefactors_json.json"
    if scale_path.is_file():
        with scale_path.open(encoding="utf-8") as scale_file:
            scale = json.load(scale_file).get("tissue_hires_scalef", 1.0)
    else:
        scale = 1.0
    adata.obs["x_pixel"] = np.rint(adata.obs["x_pixel"] * scale).astype(int)
    adata.obs["y_pixel"] = np.rint(adata.obs["y_pixel"] * scale).astype(int)

    image = cv2.imread(str(image_path))
    if image is None:
        raise ValueError(f"{slice_id}: could not read histology image {image_path}")
    return adata, metadata, image


def run_slice(spg, data_dir, output_dir, slice_id, seed, n_clusters=None):
    adata, metadata, image = read_visium_slice(data_dir, slice_id)
    truth = metadata["layer_guess"].astype("string").str.strip()
    scored = truth.notna() & truth.ne("")
    inferred_clusters = int(truth.loc[scored].nunique())
    q = inferred_clusters if n_clusters is None else n_clusters
    if q < 2 or q >= adata.n_obs:
        raise ValueError(f"{slice_id}: invalid cluster count q={q}")
    if inferred_clusters != q:
        print(
            f"{slice_id}: using requested q={q}, while layer_guess has "
            f"{inferred_clusters} non-missing classes",
            flush=True,
        )

    x_array = adata.obs["x_array"].tolist()
    y_array = adata.obs["y_array"].tolist()
    x_pixel = adata.obs["x_pixel"].tolist()
    y_pixel = adata.obs["y_pixel"].tolist()

    start = time.perf_counter()
    adjacency = spg.calculate_adj_matrix(
        x=x_pixel,
        y=y_pixel,
        x_pixel=x_pixel,
        y_pixel=y_pixel,
        image=image,
        beta=49,
        alpha=1,
        histology=True,
    )

    spg.prefilter_genes(adata, min_cells=3)
    spg.prefilter_specialgenes(adata)
    sc.pp.normalize_per_cell(adata)
    sc.pp.log1p(adata)

    p = 0.5
    length_scale = spg.search_l(
        p, adjacency, start=0.01, end=1000, tol=0.01, max_run=100
    )
    random.seed(seed)
    torch.manual_seed(seed)
    np.random.seed(seed)
    resolution = spg.search_res(
        adata,
        adjacency,
        length_scale,
        q,
        start=0.7,
        step=0.1,
        tol=5e-3,
        lr=0.05,
        max_epochs=20,
        r_seed=seed,
        t_seed=seed,
        n_seed=seed,
    )

    random.seed(seed)
    torch.manual_seed(seed)
    np.random.seed(seed)
    model = spg.SpaGCN()
    model.set_l(length_scale)
    model.train(
        adata,
        adjacency,
        init_spa=True,
        init="louvain",
        res=resolution,
        tol=5e-3,
        lr=0.05,
        max_epochs=200,
    )
    prediction, _ = model.predict()
    adata.obs["SpaGCN"] = pd.Categorical(prediction.astype(str))

    spatial_distance = spg.calculate_adj_matrix(
        x=x_array, y=y_array, histology=False
    )
    adata.obs["SpaGCN_refined"] = pd.Categorical(
        spg.refine(
            sample_id=adata.obs_names.tolist(),
            pred=adata.obs["SpaGCN"].tolist(),
            dis=spatial_distance,
            shape="hexagon",
        )
    )
    elapsed = time.perf_counter() - start

    out_slice = output_dir / slice_id
    out_slice.mkdir(parents=True, exist_ok=True)
    adata.obs.to_csv(out_slice / "metadata.tsv", sep="\t", index=True)

    prediction_by_barcode = adata.obs["SpaGCN"].astype(str)
    label_list = pd.Series(index=metadata.index, dtype="object")
    label_list.loc[prediction_by_barcode.index] = prediction_by_barcode.to_numpy()
    evaluated = scored.loc[prediction_by_barcode.index]
    evaluated = evaluated[evaluated].index
    true_evaluated = truth.loc[evaluated].astype(str)
    predicted_evaluated = prediction_by_barcode.loc[evaluated].to_numpy()
    from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score

    metrics = {
        "slice": slice_id,
        "method": "SpaGCN",
        "seed": seed,
        "q": q,
        "spots": int(adata.n_obs),
        "scored_spots": int(len(evaluated)),
        "predicted_clusters": int(prediction_by_barcode.nunique()),
        "ARI": float(adjusted_rand_score(true_evaluated, predicted_evaluated)),
        "NMI": float(normalized_mutual_info_score(true_evaluated, predicted_evaluated)),
        "length_scale": float(length_scale),
        "resolution": float(resolution),
        "elapsed_s": elapsed,
    }
    return label_list, metrics


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "slices", nargs="*", help="Slice IDs. Defaults to every slice directory."
    )
    parser.add_argument(
        "--data-dir",
        type=Path,
        default=Path(os.environ.get("DLPFC_DATA_DIR", "E:/Data/stRNA/DLPFC")),
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path(
            os.environ.get("SPAGCN_OUTPUT_DIR", "results/spatial_compare/SpaGCN")
        ),
    )
    parser.add_argument(
        "--source-dir",
        type=Path,
        default=Path(
            os.environ.get("SPAGCN_SOURCE_DIR", "E:/Projects/SpaGCN")
        ),
    )
    parser.add_argument("--seed", type=int, default=100)
    parser.add_argument(
        "--n-clusters",
        type=int,
        default=None,
        help="Use one fixed q for all selected slices. Default: infer q from layer_guess.",
    )
    args = parser.parse_args()

    if not args.data_dir.is_dir():
        parser.error(f"DLPFC input directory does not exist: {args.data_dir}")
    slices = args.slices or sorted(
        path.name for path in args.data_dir.iterdir() if path.is_dir()
    )
    if not slices or len(set(slices)) != len(slices):
        parser.error("Provide one or more unique slice IDs")

    spg = load_spagcn(args.source_dir)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    labels = {}
    metrics = []
    for slice_id in slices:
        print(f"Processing {slice_id}", flush=True)
        labels[slice_id], row = run_slice(
            spg,
            args.data_dir,
            args.output_dir,
            slice_id,
            args.seed,
            args.n_clusters,
        )
        metrics.append(row)
        print(f"Completed {slice_id}: ARI={row['ARI']:.4f}, NMI={row['NMI']:.4f}", flush=True)

    pd.to_pickle(labels, args.output_dir / "label_list.pkl")
    labels_frame = pd.DataFrame(labels)
    labels_frame.index.name = "barcode"
    labels_frame.to_csv(args.output_dir / "label_list.csv")
    metrics_path = args.output_dir / "metrics.csv"
    write_header = not metrics_path.exists()
    with metrics_path.open("a", newline="", encoding="utf-8") as metrics_file:
        writer = csv.DictWriter(metrics_file, fieldnames=list(metrics[0]))
        if write_header:
            writer.writeheader()
        writer.writerows(metrics)


if __name__ == "__main__":
    main()
