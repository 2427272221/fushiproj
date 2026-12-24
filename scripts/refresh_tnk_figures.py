"""仅从已保存的任务 8 AnnData 重新渲染 UMAP 图。"""

from pathlib import Path

import base64
import json

import scanpy as sc

import tnk_subcluster as tnk


ROOT = Path(__file__).resolve().parents[1]
PATHS = tnk.paths(ROOT)


def main() -> None:
    """读取已保存坐标和分区，不重跑分析。"""
    data = sc.read_h5ad(PATHS["adata"], backed="r")
    try:
        comparison = PATHS["figures"] / "08_harmony_vs_uncorrected.png"
        tnk.plot_space_comparison(data, comparison)
        tnk.plot_resolution_comparison(data, "uncorrected", PATHS["figures"])
    finally:
        data.file.close()

    notebook_path = ROOT / "notebooks/08_tnk_subcluster.ipynb"
    notebook = json.loads(notebook_path.read_text(encoding="utf-8"))
    image_data = base64.b64encode(comparison.read_bytes()).decode("ascii")
    for cell in notebook["cells"]:
        source = "".join(cell.get("source", []))
        if "08_harmony_vs_uncorrected.png" not in source:
            continue
        for output in cell.get("outputs", []):
            if "image/png" in output.get("data", {}):
                output["data"]["image/png"] = image_data
                break
    notebook_path.write_text(json.dumps(notebook, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    print("Notebook 内嵌对照图已同步更新")


if __name__ == "__main__":
    main()
