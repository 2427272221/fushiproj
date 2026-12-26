"""任务 19。核对 Geneformer V1 文件，流式构造秩序列。逐细胞内容仅在本地保存。"""
import argparse
import hashlib
import json
import pickle
import time
from pathlib import Path
from urllib.request import urlopen

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "data/processed/adata_annotated.h5ad"
LOCAL = ROOT / "data/interim/19_local"
MODEL = LOCAL / "model"
TABLE = ROOT / "results/tables"
REV = "1f7fbae4e469a5f4f1af8c111a529cfe1b3829f5"
SHA = {
    "config.json": "9cf69ca3bdb0215c4188b54c451b6f02adfe68b8f66011a57d0f32845133fd4b",
    "model.safetensors": "a5e33a757431643b3697de7ef6127950cdc49e06e58d4266b3a3ab191b683f14",
    "ensembl_mapping_dict_gc30M.pkl": "eac0fb0b3007267871b6305ac0003ceba19d4f28d85686cb9067ecf142787869",
    "gene_median_dictionary_gc30M.pkl": "b3b589bb5ec75040d05fc44dd6bf0184cf87f3c362cf158d196a6ed3b7fe5f39",
    "gene_name_id_dict_gc30M.pkl": "55e67962e79c0039a6c32d43c5c99f38e51964bbcfa32f736150ee1e285c438c",
    "token_dictionary_gc30M.pkl": "ab9dc40973fa5224d77b793e2fd114cacf3d08423ed9c4c49caf0ba9c7f218f1",
}
N, G, LIMIT = 96699, 29634, 2048


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def save_json(path, obj):
    tmp = path.with_suffix(".tmp.json")
    tmp.write_text(json.dumps(obj, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    assert json.loads(tmp.read_text(encoding="utf-8")) == obj
    tmp.replace(path)


def verify():
    # 只允许读取已固定且校验通过的官方词典。
    for name, sha in SHA.items():
        if digest(MODEL / name) != sha:
            raise ValueError(f"{name} 内容与锁定版本不符")


def download():
    # 仅显式选择下载时联网。下载目标固定，不把本地数据传给模型服务。
    MODEL.mkdir(exist_ok=True, parents=True)
    for name, expected in SHA.items():
        path = MODEL / name
        if path.exists():
            if digest(path) != expected:
                raise ValueError(f"{name} 已存在且版本不符，请先分开存放")
            continue
        folder = "geneformer/gene_dictionaries_30m" if name.endswith(".pkl") else "Geneformer-V1-10M"
        url = f"https://huggingface.co/ctheodoris/Geneformer/resolve/{REV}/{folder}/{name}"
        tmp = path.with_suffix(".part")
        with urlopen(url, timeout=120) as r, tmp.open("wb") as output:
            while buf := r.read(1024**2):
                output.write(buf)
        if digest(tmp) != expected:
            raise ValueError(f"{name} 下载校验失败")
        tmp.replace(path)
        print(name, path.stat().st_size, "字节，SHA256 通过")
    verify()


def mapping(genes):
    def read(prefix):
        with (MODEL / (prefix + "_gc30M.pkl")).open("rb") as f:
            return pickle.load(f)
    names = read("gene_name_id_dict")
    ids = read("ensembl_mapping_dict")
    medians = read("gene_median_dictionary")
    vocab = read("token_dictionary")
    assert vocab["<pad>"] == 0 and vocab["<mask>"] == 1 and len(vocab) == 25426
    assert genes.is_unique and len(genes) == G
    # 精确匹配符号。按 V1 的 Ensembl 对照表合并重复映射，未匹配的符号不猜别名。
    ens = [names.get(g) for g in genes]
    target = [ids.get(e) for e in ens]
    valid = [e if e in vocab and e in medians else None for e in target]
    index, unique = pd.factorize(np.asarray(valid, dtype=object), sort=False)
    keep = index >= 0
    tokens = np.array([vocab[e] for e in unique], dtype=np.uint16)
    med = np.array([medians[e] for e in unique], dtype=np.float64)
    assert len(np.unique(tokens)) == len(med) and 1 < tokens.min() <= tokens.max() < 25426
    assert np.isfinite(med).all() and med.min() > 0
    transform = sparse.csr_matrix((np.ones(keep.sum(), np.int32), (np.flatnonzero(keep), index[keep])),
                                  shape=(G, len(med)))
    info = dict(genes=G, vocab_genes=len(vocab)-2, symbols_with_id=sum(e is not None for e in ens),
                direct_vocab_symbols=sum(e in vocab for e in ens),
                mapped_symbols=int(keep.sum()), unique_tokens=len(tokens),
                merged_symbols=int(keep.sum())-len(tokens), pct_symbols=float(100*keep.mean()),
                pct_unique_of_input=100*len(tokens)/G)
    print("基因映射", info, flush=True)
    return transform, tokens, med, info


def read_obs(f):
    frame = ad.io.read_elem(f["obs"])[["Cell_type", "Sample", "Sample_Origin", "leiden"]]
    assert len(frame) == N and frame.index.is_unique and not frame.isna().any().any()
    assert frame.leiden.nunique() == frame.Sample.nunique() == 26
    assert frame.Cell_type.nunique() == 8 and frame.Cell_type.eq("NK cells").sum() == 8393
    return frame


def sample_rows(obs, n):
    # 最大余数法精确分配样本量。固定簇顺序和种子，使短测包含在两个备选集合内。
    groups = obs.leiden.to_numpy(int)
    sizes = np.bincount(groups)
    quota, residual = np.divmod(sizes*n, len(obs))
    quota[np.argsort(-residual, kind="stable")[:n-quota.sum()]] += 1
    rng = np.random.default_rng(19)
    rows = np.sort(np.concatenate([rng.permutation(np.flatnonzero(groups == i))[:q]
                                   for i, q in enumerate(quota)]))
    np.testing.assert_array_equal(np.bincount(groups[rows], minlength=len(sizes)), quota)
    assert len(np.unique(rows)) == n and abs(quota - sizes*n/len(obs)).max() < 1
    return rows


def prepare():
    start = time.perf_counter()
    verify()
    TABLE.mkdir(exist_ok=True, parents=True)
    with h5py.File(SOURCE) as f:
        obs = read_obs(f)
        genes = ad.io.read_elem(f["var"]).index
        t, tokens, med, info = mapping(genes)
        save_json(LOCAL / "mapping.json", info)
        counts = ad.io.sparse_dataset(f["layers/counts"])
        print("原始计数", counts.shape, counts.format, counts.dtype)
        assert tuple(counts.shape) == (N, G)
        if counts.format == "csc":
            # 按列存放时先在内存中稀疏转行，避免对每个细胞块反复扫描全文件。
            counts = counts.to_memory().tocsr()
        assert counts.format == "csr"
        assert np.issubdtype(counts.dtype, np.integer)
        lens = np.zeros(N, np.int32)
        total = np.zeros(N, np.int64)
        covered, kept = total.copy(), total.copy()
        pilot = sample_rows(obs, 1000)
        subset = sample_rows(obs, 20000)
        assert np.isin(pilot, subset).all()
        # 顺序写入固定宽度的本地数组。零仅用于补齐，推理时根据有效长度动态裁切。
        tmp = LOCAL / "tokens.tmp.npy"
        out = np.lib.format.open_memmap(tmp, mode="w+", dtype=np.uint16, shape=(N, LIMIT))
        for a in range(0, N, 4096):
            b = min(a+4096, N)
            block = counts[a:b, :]
            block.eliminate_zeros()
            assert block.data.min() > 0
            total[a:b] = np.asarray(block.sum(axis=1)).ravel()
            x = (block @ t).tocsr()
            x.sort_indices()
            covered[a:b] = np.asarray(x.sum(axis=1)).ravel()
            lens[a:b] = np.diff(x.indptr)
            z = np.zeros((b-a, LIMIT), dtype=np.uint16)
            for i in range(b-a):
                l, r = x.indptr[i:i+2]
                cols, values = x.indices[l:r], x.data[l:r]
                score = values / total[a+i] * 10000 / med[cols]
                order = np.argsort(-score)[:LIMIT]
                z[i, :len(order)] = tokens[cols[order]]
                kept[a+i] = values[order].sum()
            out[a:b] = z
            out.flush()
            if b % 16384 == 0 or b == N:
                print("已编码", b, "细胞，累计秒", round(time.perf_counter()-start, 2))
        del out
        assert lens.min() > 0 and (total >= covered).all() and (covered >= kept).all() and kept.min() > 0
        assert (covered[lens <= LIMIT] == kept[lens <= LIMIT]).all()
        tmp.replace(LOCAL / "tokens.npy")
        np.savez(LOCAL / "rows.npz", names=obs.index.to_numpy(str), lengths=np.minimum(lens, LIMIT),
                 pilot=pilot, subset=subset, raw_lengths=lens)
    info.update(cells=N, umi=int(total.sum()), umi_mapped=int(covered.sum()), umi_input=int(kept.sum()),
                pct_umi_mapped=float(100*covered.sum()/total.sum()),
                pct_umi_input=float(100*kept.sum()/total.sum()), truncated_cells=int((lens > LIMIT).sum()),
                pct_truncated=float(100*(lens > LIMIT).mean()), min_tokens=int(lens.min()),
                median_tokens=float(np.median(lens)), max_before_cut=int(lens.max()),
                pilot_mean_tokens=float(np.minimum(lens[pilot], LIMIT).mean()),
                full_mean_tokens=float(np.minimum(lens, LIMIT).mean()),
                low_coverage=bool(info["pct_symbols"] < 50 or 100*covered.sum()/total.sum() < 80),
                preparation_s=round(time.perf_counter()-start, 3))
    save_json(TABLE / "19_coverage.json", info)
    print("覆盖核验", info)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--download-only", action="store_true", help="下载固定模型并核验，不读取表达矩阵")
    if parser.parse_args().download_only:
        download()
    else:
        prepare()
