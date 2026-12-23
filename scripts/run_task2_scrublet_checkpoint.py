"""逐样本运行 Scrublet，并在每个样本完成后保存可恢复检查点。"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc


def atomic_json(payload: dict, path: Path) -> None:
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    temporary.replace(path)


def atomic_scores(frame: pd.DataFrame, path: Path) -> None:
    temporary = path.with_name(path.name + ".tmp")
    frame.to_csv(temporary, compression="gzip", index=True, index_label="cell_id")
    temporary.replace(path)


def sample_slug(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value).strip("_") or "sample"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, required=True)
    parser.add_argument("--cache", type=Path, required=True)
    args = parser.parse_args()

    project_root = args.project_root.resolve()
    cache_path = args.cache.expanduser().resolve()
    checkpoint_dir = project_root / "data" / "interim" / "scrublet_checkpoints"
    summary_path = project_root / "results" / "tables" / "02_qc_scrublet_by_sample.csv"
    scores_path = project_root / "data" / "interim" / "02_qc_scrublet_scores_by_cell.csv.gz"
    checkpoint_dir.mkdir(parents=True, exist_ok=True)
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    scores_path.parent.mkdir(parents=True, exist_ok=True)

    print(f"Loading raw-count cache {cache_path}", flush=True)
    adata = ad.read_h5ad(cache_path)
    assert adata.shape == (100_217, 29_634), adata.shape
    assert {"Sample", "Sample_Origin", "Cell_type"}.issubset(adata.obs.columns)
    assert len(adata.obs["Sample"].unique()) == 26

    all_scores: list[pd.DataFrame] = []
    summary_rows: list[dict] = []
    groups = adata.obs.groupby("Sample", observed=True, sort=False)
    for sample_number, (sample_name, group) in enumerate(groups, start=1):
        sample_name = str(sample_name)
        expected_rate = 0.008 * len(group) / 1_000
        slug = sample_slug(sample_name)
        score_path = checkpoint_dir / f"{slug}_scores.csv.gz"
        meta_path = checkpoint_dir / f"{slug}_summary.json"
        cell_ids = group.index

        checkpoint_valid = False
        if score_path.exists() and meta_path.exists():
            try:
                metadata = json.loads(meta_path.read_text(encoding="utf-8"))
                saved_scores = pd.read_csv(score_path, index_col="cell_id")
                saved_scores["scrublet_predicted_doublet"] = (
                    saved_scores["scrublet_predicted_doublet"].astype(str).str.lower().map({"true": True, "false": False})
                )
                checkpoint_valid = (
                    metadata.get("Sample") == sample_name
                    and int(metadata.get("n_cells", -1)) == len(group)
                    and abs(float(metadata.get("expected_doublet_rate", -1)) - expected_rate) < 1e-12
                    and saved_scores.index.is_unique
                    and len(saved_scores) == len(group)
                    and set(saved_scores.index) == set(cell_ids)
                    and saved_scores["scrublet_predicted_doublet"].notna().all()
                )
            except (OSError, ValueError, KeyError, TypeError, json.JSONDecodeError):
                checkpoint_valid = False

        if checkpoint_valid:
            print(
                f"[{sample_number:02d}/26] {sample_name}: using saved checkpoint "
                f"(n={len(group):,}, expected_rate={expected_rate:.4%})",
                flush=True,
            )
        else:
            print(
                f"[{sample_number:02d}/26] {sample_name}: running Scrublet "
                f"(n={len(group):,}, expected_rate={expected_rate:.4%})",
                flush=True,
            )
            sample_adata = adata[cell_ids].copy()
            sc.pp.scrublet(
                sample_adata,
                expected_doublet_rate=expected_rate,
                n_prin_comps=30,
                random_state=0,
                verbose=False,
            )
            saved_scores = sample_adata.obs[["doublet_score", "predicted_doublet"]].copy()
            saved_scores.columns = ["scrublet_score", "scrublet_predicted_doublet"]
            saved_scores.index.name = "cell_id"
            saved_scores["scrublet_predicted_doublet"] = saved_scores["scrublet_predicted_doublet"].astype(bool)
            scores = saved_scores["scrublet_score"]
            predicted = saved_scores["scrublet_predicted_doublet"]
            metadata = {
                "Sample": sample_name,
                "Sample_Origin": str(group["Sample_Origin"].iloc[0]),
                "n_cells": int(len(group)),
                "expected_doublet_rate": float(expected_rate),
                "predicted_doublets": int(predicted.sum()),
                "predicted_doublet_pct": float(predicted.mean() * 100),
                "score_median": float(scores.median()),
                "score_p95": float(scores.quantile(0.95)),
                "score_p99": float(scores.quantile(0.99)),
                "score_max": float(scores.max()),
                "automatic_threshold": float(sample_adata.uns.get("scrublet", {}).get("threshold", np.nan)),
            }
            atomic_scores(saved_scores, score_path)
            atomic_json(metadata, meta_path)
            del sample_adata
            print(
                f"[{sample_number:02d}/26] {sample_name}: checkpoint saved; "
                f"predicted={metadata['predicted_doublets']:,} "
                f"({metadata['predicted_doublet_pct']:.2f}%)",
                flush=True,
            )

        summary_rows.append(metadata)
        saved_scores = saved_scores.reindex(cell_ids)
        all_scores.append(saved_scores)

    scrublet_summary = pd.DataFrame(summary_rows)
    scrublet_scores = pd.concat(all_scores).reindex(adata.obs_names)
    assert scrublet_summary["Sample"].nunique() == 26
    assert len(scrublet_scores) == adata.n_obs
    assert scrublet_scores[["scrublet_score", "scrublet_predicted_doublet"]].notna().all().all()

    temporary_summary = summary_path.with_name(summary_path.name + ".tmp")
    scrublet_summary.to_csv(temporary_summary, index=False)
    temporary_summary.replace(summary_path)
    atomic_scores(scrublet_scores, scores_path)

    weighted_doublet_pct = (
        scrublet_summary["predicted_doublets"].sum() / scrublet_summary["n_cells"].sum() * 100
    )
    print(f"Scrublet samples: {len(scrublet_summary)}", flush=True)
    print(f"Expected-rate range: {scrublet_summary.expected_doublet_rate.min():.4%}–{scrublet_summary.expected_doublet_rate.max():.4%}", flush=True)
    print(f"Predicted doublets: {scrublet_summary.predicted_doublets.sum():,}/{len(scrublet_scores):,} ({weighted_doublet_pct:.2f}%)", flush=True)
    print(f"Summary: {summary_path}", flush=True)
    print(f"Scores: {scores_path}", flush=True)


if __name__ == "__main__":
    main()
