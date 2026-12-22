"""检查单细胞分析环境并读取 Scanpy 的 PBMC 3k 示例数据。"""

from importlib.metadata import version

import anndata
import scanpy as sc
import squidpy as sq


def main() -> None:
    print(f"scanpy={version('scanpy')}")
    print(f"squidpy={version('squidpy')}")
    print(f"anndata={version('anndata')}")

    # PBMC 3k 只用于检查包导入、数据下载和 AnnData 读取是否正常。
    adata = sc.datasets.pbmc3k()
    print(f"pbmc3k_shape={adata.shape}")


if __name__ == "__main__":
    main()
