"""只对任务 15 已预先登记的 TCGA 肺腺癌替换及一条指定参考计算 LLR。"""
import json
import platform
import sys
from hashlib import sha256
from time import perf_counter

import numpy as np
import pandas as pd
import torch
import transformers
from safetensors.torch import load_file
from transformers import EsmConfig, EsmForMaskedLM

from task15_sites import INPUT_SHA, LOCAL, NOTE, SITES, TABLE, manifest, sequences, sha

FROZEN = "c90e8c928c4ffe5bd280509db3fa0dc577116de55a6ee116f25eedb2efc9fbaa"
PILOT = LOCAL / "pilot.json"
RUN = TABLE / "15_esm_run.json"
SCORES = TABLE / "15_esm_scores.csv"


def model_and_vocab():
    for name in ("esm150.safetensors", "config.json", "vocab.txt", "GRCh37.fa.gz"):
        assert sha(LOCAL / name) == INPUT_SHA[name], name
    vocab = {aa: i for i, aa in enumerate((LOCAL / "vocab.txt").read_text().splitlines())}
    config = EsmConfig.from_json_file(LOCAL / "config.json")
    assert len(vocab) == config.vocab_size == 33 and config.mask_token_id == vocab["<mask>"]
    net = EsmForMaskedLM(config)
    weights = load_file(LOCAL / "esm150.safetensors", device="cpu")
    # safetensors 省略与词嵌入共享的输出权重。旧版保存了不参与训练的位置索引。
    weights["lm_head.decoder.weight"] = weights["esm.embeddings.word_embeddings.weight"]
    if "esm.embeddings.position_ids" not in net.state_dict():
        weights.pop("esm.embeddings.position_ids", None)
    net.load_state_dict(weights, strict=True)
    net.tie_weights()
    assert net.lm_head.decoder.weight is net.esm.embeddings.word_embeddings.weight
    return net.eval(), vocab


@torch.inference_mode()
def masked_position(net, vocab, seq, pos, wt):
    # pos 从 1 开始，start 从 0 开始。序列首位为 <cls>，掩码下标刚好为 pos-start。
    start = max(0, min(pos - 1 - 196, len(seq) - 393))
    window = seq[start:start+393]
    i = pos - start
    assert window[i-1] == wt and 1 <= i <= len(window)
    tokens = [vocab["<cls>"], *(vocab[aa] for aa in window), vocab["<eos>"]]
    assert tokens[i] == vocab[wt]
    tokens[i] = vocab["<mask>"]
    y = net(input_ids=torch.tensor([tokens])).logits[0, i].log_softmax(-1)
    assert torch.isfinite(y).all() and abs(y.exp().sum().item() - 1) < 1e-5
    return y, start + 1, start + len(window)


def main(mode):
    assert mode in ("pilot", "batch")
    plan = pd.read_csv(SITES)
    # 规范化换行，以便 git 在 Windows 上转换 CRLF 后仍可重跑。
    assert sha256(SITES.read_text(encoding="utf-8").encode()).hexdigest() == FROZEN
    assert manifest(plan) in NOTE.read_text(encoding="utf-8")
    seq = sequences()
    torch.set_num_threads(4)
    start = perf_counter()
    net, vocab = model_and_vocab()
    info = dict(python=platform.python_version(), torch=torch.__version__,
                transformers=transformers.__version__, device="cpu", threads=torch.get_num_threads(),
                model="facebook/esm2_t30_150M_UR50D", weights_sha256=INPUT_SHA["esm150.safetensors"],
                selection_sha256_lf=FROZEN, max_window=393, parameters=sum(p.numel() for p in net.parameters()),
                load_with_checksum_s=perf_counter()-start)
    print("模型就绪", info, flush=True)
    if mode == "pilot":
        assert len(plan[(plan.gene == "TP53") & (plan.variant == "R175H")]) == 1
        start = perf_counter()
        probs, a, b = masked_position(net, vocab, seq["TP53"], 175, "R")
        llr = (probs[vocab["H"]] - probs[vocab["R"]]).item()
        pilot = dict(gene="TP53", variant="R175H", start=a, end=b, llr=llr,
                     first_forward_s=perf_counter()-start, selection_sha256_lf=FROZEN)
        PILOT.write_text(json.dumps(pilot, indent=2) + "\n")
        print("短测", pilot, flush=True)
        return
    pilot = json.loads(PILOT.read_text())
    assert pilot["selection_sha256_lf"] == FROZEN
    start = perf_counter()
    rows = []
    for j, ((g, p), block) in enumerate(plan.groupby(["gene", "pos"]), 1):
        wt, = block.wt.unique()
        probs, a, b = masked_position(net, vocab, seq[g], p, wt)
        for row in block.itertuples():
            rows.append((row.Index, a, b, probs[vocab[wt]].item(), probs[vocab[row.mut]].item()))
        if j % 20 == 0:
            print("已推理残基", j, "总耗时（秒）", round(perf_counter()-start, 2), flush=True)
    scores = plan.join(pd.DataFrame(rows, columns=["id", "window_start", "window_end",
                                                    "ln_p_wt", "ln_p_mut"]).set_index("id"))
    scores["llr"] = scores.ln_p_mut - scores.ln_p_wt
    real = scores.group != "reference"
    scores.loc[real, "site_llr"] = scores[real].groupby(["gene", "pos"]).llr.transform("mean")
    check = scores.loc[(scores.gene == "TP53") & (scores.variant == "R175H"), "llr"].item()
    assert abs(check - pilot["llr"]) < 1e-5 and j == 194
    assert np.isfinite(scores.llr).all() and scores.site_llr.isna().equals(~real)
    info.update(pilot=pilot, pilot_abs_diff=abs(check-pilot["llr"]), n_positions=j,
                n_variants_observed=int(real.sum()), n_reference=int((~real).sum()),
                batch_s=perf_counter()-start)
    scores.to_csv(SCORES, index=False, float_format="%.12g")
    RUN.write_text(json.dumps(info, indent=2) + "\n")
    print("批量核对", info)


if __name__ == "__main__":
    main(sys.argv[1])
