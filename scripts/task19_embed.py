"""任务 19。短测后按预先约定的预算运行 V1，断点只保存到本地。"""
import argparse
import json
import platform
import resource
from time import perf_counter

import numpy as np
import safetensors
import torch
import transformers
from safetensors.torch import load_file
from transformers import BertConfig, BertModel

from task19_prepare import LOCAL, MODEL, TABLE, SHA, REV, LIMIT, N, digest, save_json, verify

BATCH, BUDGET_H = 4, 18
PILOT = LOCAL / "pilot.json"
BLOCKS = LOCAL / "blocks"


def model():
    verify()
    cfg = BertConfig.from_json_file(str(MODEL / "config.json"))
    assert (cfg.num_hidden_layers, cfg.hidden_size, cfg.max_position_embeddings) == (6, 256, LIMIT)
    cfg._attn_implementation = "sdpa"
    net = BertModel(cfg, add_pooling_layer=False)
    weights = load_file(MODEL / "model.safetensors", device="cpu")
    # 只抽取编码器输出。完整加载并严格校验六层，不需要掩码预测头。
    state = {k.removeprefix("bert."): v for k, v in weights.items() if k.startswith("bert.")}
    if "embeddings.position_ids" not in net.state_dict():
        state.pop("embeddings.position_ids", None)
    net.load_state_dict(state, strict=True)
    return net.eval().requires_grad_(False)


def pool(y, mask):
    return y.masked_fill(~mask[:, :, None], 0.).sum(1) / mask.sum(1)[:, None].float()


def batch_inputs(tokens, lengths, idx):
    batch = tokens[idx, :lengths[idx].max()].astype(np.int64)
    ids = torch.from_numpy(batch)
    mask = ids.ne(0)
    assert np.array_equal(mask.sum(1).numpy(), lengths[idx])
    return ids, mask


def encode(net, ids, mask):
    hidden = net(ids, attention_mask=mask).last_hidden_state
    return pool(hidden, mask)


def check(net, tokens, lengths, pilot):
    # 比较含补齐位的整批与无补齐的单条推理。只运行到第五层应得到同一个倒数第二层。
    ix = pilot[np.argsort(lengths[pilot])[[0, 200, 600, -1]]]
    ids, mask = batch_inputs(tokens, lengths, ix)
    ref = net(ids, attention_mask=mask, output_hidden_states=True).hidden_states[-2]
    y = pool(ref, mask)
    net.encoder.layer = net.encoder.layer[:-1]
    z = encode(net, ids, mask)
    one = torch.cat([encode(net, *batch_inputs(tokens, lengths, [i])) for i in ix])
    torch.testing.assert_close(z, y, rtol=1e-5, atol=1e-6)
    torch.testing.assert_close(one, y, rtol=1e-4, atol=1e-5)
    return dict(prefix_max_abs=(z-y).abs().max().item(), padding_max_abs=(one-y).abs().max().item())


def forward(net, tokens, lengths, idx, path, fingerprint):
    start = perf_counter()
    order = np.argsort(lengths[idx], kind="stable")
    result = np.empty((len(idx), 256), np.float32)
    for j in range(0, len(idx), BATCH):
        p = order[j:j+BATCH]
        result[p] = encode(net, *batch_inputs(tokens, lengths, idx[p])).numpy()
        if path.stem == "part000" and (j+BATCH) % 200 == 0:
            print("短测", j+BATCH, "秒", round(perf_counter()-start, 2))
    sec = perf_counter() - start
    assert np.isfinite(result).all() and result.std(axis=0).max() > 0
    tmp = path.with_suffix(".tmp.npz")
    np.savez(tmp, idx=idx, vectors=result, seconds=sec, fingerprint=fingerprint)
    tmp.replace(path)


def read_block(path, idx, fingerprint):
    with np.load(path) as data:
        assert data["fingerprint"].item() == fingerprint
        np.testing.assert_array_equal(data["idx"], idx)
        vec = data["vectors"]
        assert vec.shape == (len(idx), 256) and np.isfinite(vec).all()
        return vec, data["seconds"].item()


@torch.inference_mode()
def main(stage):
    torch.set_num_threads(4)
    torch.set_num_interop_threads(1)
    start = perf_counter()
    BLOCKS.mkdir(exist_ok=True)
    with np.load(LOCAL / "rows.npz") as z:
        pilot, subset, lengths = z["pilot"], z["subset"], z["lengths"]
    tokens = np.load(LOCAL / "tokens.npy", mmap_mode="r")
    assert tokens.shape == (N, LIMIT) and (lengths >= 1).all() and (lengths <= LIMIT).all()
    fingerprint = f"{REV}:v1-layer5-mean-fp32:{digest(LOCAL / 'tokens.npy')}"
    net = model()
    info = dict(model="ctheodoris/Geneformer-V1-10M", revision=REV, sha256=SHA,
                python=platform.python_version(), torch=torch.__version__, transformers=transformers.__version__,
                safetensors=safetensors.__version__, numpy=np.__version__, cpu_threads=torch.get_num_threads(),
                batch=BATCH, dtype="float32", layer=5, pooling="mean_nonpadding", max_tokens=LIMIT,
                encoder_parameters=sum(p.numel() for p in net.parameters()))
    info.update(check(net, tokens, lengths, pilot))
    print("推理配置与等价检查", info, "启动秒", round(perf_counter()-start, 3))
    first = BLOCKS / "part000.npz"
    if stage == "pilot":
        forward(net, tokens, lengths, pilot, first, fingerprint)
        _, elapsed = read_block(first, pilot, fingerprint)
        full_h = elapsed*N/len(pilot)/3600
        selected = N if full_h <= BUDGET_H else 20000
        timing = dict(pilot_cells=len(pilot), pilot_s=elapsed, extrapolate_full_h=full_h,
                      extrapolate_20k_h=elapsed*20/3600, budget_h=BUDGET_H, selected_cells=selected)
        save_json(PILOT, timing)
        print("先导结果与预算选择", timing)
        return
    timing = json.loads(PILOT.read_text())
    assert timing["pilot_s"] == read_block(first, pilot, fingerprint)[1]
    assert timing["selected_cells"] == (N if timing["pilot_s"]*N/1000 <= BUDGET_H*3600 else 20000)
    rows = np.arange(N) if timing["selected_cells"] == N else subset
    # 短测结果直接复用。第二段覆盖剩余分层子集，最后一段覆盖其余细胞。
    order = np.r_[pilot, np.setdiff1d(subset, pilot), np.setdiff1d(rows, subset)]
    np.testing.assert_array_equal(np.sort(order), rows)
    all_vec = np.empty((len(rows), 256), np.float32)
    total = 0.
    for k, a in enumerate(range(0, len(rows), 1000)):
        path = BLOCKS / f"part{k:03d}.npz"
        idx = order[a:a+1000]
        if not path.exists():
            forward(net, tokens, lengths, idx, path, fingerprint)
        vec, elapsed = read_block(path, idx, fingerprint)
        all_vec[np.searchsorted(rows, idx)] = vec
        total += elapsed
        print(f"已回读 {a+len(idx)}/{len(rows)}，该块 {elapsed:.2f} 秒，累计 {total/3600:.4f} 小时")
    assert np.isfinite(all_vec).all() and np.all(all_vec.std(axis=0) > 0)
    tmp = LOCAL / "embedding.tmp.npz"
    np.savez(tmp, rows=rows, vectors=all_vec)
    tmp.replace(LOCAL / "embedding.npz")
    info.update(timing, actual_forward_s=total, peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
    save_json(TABLE / "19_inference.json", info)
    print("表征形状", all_vec.shape, "实际累计秒", total, "峰值 MiB", info["peak_rss_mib"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["pilot", "run"])
    main(parser.parse_args().stage)
