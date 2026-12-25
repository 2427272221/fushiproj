"""任务 11 只读检查。避免载入完整单细胞矩阵。"""
from pathlib import Path
from importlib.metadata import version, PackageNotFoundError
import json
import os
import platform
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
out = ROOT / "data/interim/11_local"
out.mkdir(parents=True, exist_ok=True)
result = {"python": sys.version, "executable": sys.executable,
          "platform": platform.platform(), "logical_cpus": os.cpu_count()}
result["versions"] = {}
for name in ["cell2location", "scvi-tools", "torch", "scanpy", "anndata", "pyro-ppl", "numpy", "pandas", "h5py"]:
    try:
        result["versions"][name] = version(name)
    except PackageNotFoundError:
        result["versions"][name] = None
result["memory"] = Path("/proc/meminfo").read_text().splitlines()[:5]
for name, command in {
    "gpu": ["/usr/lib/wsl/lib/nvidia-smi", "--query-gpu=name,memory.total", "--format=csv,noheader"],
    "processes": ["ps", "-eo", "pid,comm,rss,args", "--sort=-rss"],
}.items():
    try:
        run = subprocess.run(command, capture_output=True, text=True, timeout=15)
        # 仅记录前几个常驻进程，避免输出其他应用参数。
        result[name] = run.stdout if name == "gpu" else "\n".join(" ".join(x.split()[:3]) for x in run.stdout.splitlines()[:8])
        if name == "gpu":
            result["gpu_error"] = run.stderr[:300]
    except Exception as exc:
        result[name] = str(exc)
result["disk_free_gib"] = round(shutil.disk_usage(ROOT).free / 2**30, 2)
if result["versions"]["torch"]:
    import torch
    result["cuda_available"] = torch.cuda.is_available()
    result["torch_threads"] = torch.get_num_threads()
import anndata as ad
import h5py
with h5py.File(ROOT / "data/processed/adata_annotated.h5ad") as handle:
    obs = ad.io.read_elem(handle["obs"])
    var = ad.io.read_elem(handle["var"])
    counts = handle["layers/counts"]
    result["reference"] = {"shape": [int(x) for x in counts.attrs["shape"]],
        "counts_dtype": str(counts["data"].dtype), "counts_nnz": int(counts["data"].shape[0]),
        "obs_columns": list(obs.columns), "var_columns": list(var.columns),
        "var_preview": var.head().reset_index().astype(str).to_dict("records"),
        "clusters": obs.leiden.astype(str).value_counts().to_dict()}
(out / "environment.json").write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf8")
print(json.dumps(result, ensure_ascii=False, indent=2), flush=True)
