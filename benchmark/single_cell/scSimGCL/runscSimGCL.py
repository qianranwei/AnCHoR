import argparse
import os
import time
from pathlib import Path

import numpy as np
import scanpy as sc
import torch
from sklearn.cluster import KMeans
from torch.utils.data import DataLoader


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("dataname")
    parser.add_argument(
        "--data-dir",
        default=os.environ.get("DATA_DIR", "/data/coding/DATASETS"),
    )
    parser.add_argument(
        "--scsimgcl-dir",
        default=os.environ.get("SCSIMGCL_DIR", "/data/coding/scSimGCL"),
    )
    parser.add_argument(
        "--output-dir",
        default=os.environ.get(
            "OUTPUT_DIR", "/data/coding/results/compare/scSimGCL"
        ),
    )
    args = parser.parse_args()

    dataset_dir = Path(args.data_dir) / args.dataname
    data_path = dataset_dir / f"{args.dataname}_hvg.h5ad"
    if not data_path.exists():
        data_path = dataset_dir / f"{args.dataname}.h5ad"
    if not data_path.exists():
        parser.error(f"Could not find an h5ad file for {args.dataname} in {dataset_dir}")

    scsimgcl_dir = Path(args.scsimgcl_dir).resolve()
    if not (scsimgcl_dir / "main.py").is_file():
        parser.error(f"scSimGCL source directory does not contain main.py: {scsimgcl_dir}")
    os.chdir(scsimgcl_dir)

    from main import train
    from scSimGCL import Model
    from utils import CellDataset, device, loader_construction, setup_seed

    adata = sc.read_h5ad(data_path)
    if adata.n_obs < 2:
        parser.error(f"Dataset {args.dataname} must contain at least two cells")
    if adata.obs.shape[1] == 0:
        parser.error(f"Dataset {args.dataname} must have a label column in adata.obs")

    labels = adata.obs.iloc[:, 0].to_numpy()
    n_clusters = np.unique(labels).size
    if not 1 < n_clusters < adata.n_obs:
        parser.error(f"Invalid cluster count ({n_clusters}) for {args.dataname}")

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    model_path = output_dir / f"{args.dataname}_model.pth"

    setup_seed(1)
    train_loader, test_loader, input_dim = loader_construction(str(data_path.resolve()))

    start = time.perf_counter()
    best_epoch, _, z_train_epoch, z_test_epoch, _, _, _, _ = train(
        train_loader,
        test_loader,
        input_dim,
        graph_head=5,
        phi=0.45,
        gcn_dim=277,
        mlp_dim=118,
        prob_feature=0.1,
        prob_edge=0.5,
        tau=0.8,
        alpha=0.55,
        beta=0.4,
        lambda_cl=0.8871,
        dropout=0.4,
        lr=0.001,
        seed=1,
        epochs=200,
        save_model_path=str(model_path),
        device=device,
    )

    z_test = np.vstack(z_test_epoch[best_epoch])
    kmeans = KMeans(n_clusters=n_clusters, random_state=1, n_init=20).fit(z_test)
    cluster_centers = kmeans.cluster_centers_

    full_loader = DataLoader(
        CellDataset(adata.X, labels), batch_size=128, shuffle=False, num_workers=0
    )

    model = Model(
        input_dim=input_dim,
        graph_head=5,
        phi=0.45,
        gcn_dim=277,
        mlp_dim=118,
        prob_feature=0.1,
        prob_edge=0.5,
        tau=0.8,
        alpha=0.55,
        beta=0.4,
        dropout=0.4,
    ).to(device)
    checkpoint = torch.load(model_path, map_location=device)
    model.load_state_dict(checkpoint["net"])
    model.eval()

    full_embeddings = []
    with torch.no_grad():
        for batch_x, _ in full_loader:
            batch_z, _, _ = model(batch_x.float().to(device))
            full_embeddings.append(batch_z.cpu().numpy())

    full_embeddings = np.vstack(full_embeddings)
    predictions = KMeans(
        n_clusters=n_clusters, init=cluster_centers, n_init=1, random_state=1
    ).fit_predict(full_embeddings)

    result_path = output_dir / f"{args.dataname}_all_labels.csv"
    result = np.column_stack((adata.obs_names, predictions))
    np.savetxt(
        result_path,
        result,
        delimiter=",",
        fmt="%s",
        header="Cell_ID,Cluster_Label",
        comments="",
    )

    elapsed = time.perf_counter() - start
    with (output_dir / "metrics.csv").open("a", encoding="utf-8") as metrics_file:
        metrics_file.write(f'"{args.dataname}" "scSimGCL" {elapsed}\n')

    print(f"Saved labels to {result_path}")
    print(f"Training and full-data clustering elapsed: {elapsed:.2f} seconds")


if __name__ == "__main__":
    main()
