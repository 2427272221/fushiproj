"""任务 19。分块计算欧氏最近邻，排除自身，再单独排除同一样本。"""
import numpy as np
import torch
from scipy.spatial.distance import cdist

K = 15


def neighbors(space, samples):
    # 不构造全尺寸距离矩阵。转为双精度并中心化，减小内积展开的数值误差。
    x = torch.tensor(np.ascontiguousarray(space), dtype=torch.float64)
    x -= x.mean(0)
    norms = x.square().sum(1)
    group = torch.as_tensor(samples, dtype=torch.long)
    out = np.empty((2, len(space), K), np.int32)
    for a in range(0, len(x), 256):
        b = min(len(x), a+256)
        dist = torch.addmm(norms[None, :], x[a:b], x.T, alpha=-2)
        dist[torch.arange(b-a), torch.arange(a, b)] = torch.inf
        for j in (0, 1):
            if j:
                dist.masked_fill_(group[a:b, None] == group[None, :], torch.inf)
            # 每行省略相同的查询向量模长平方，不改变排序。等距时按原始行序。
            val, ids = dist.topk(K+1, largest=False, sorted=True)
            assert torch.isfinite(val[:, -1]).all()
            out[j, a:b] = ids[:, :K].numpy()
            tied = torch.where((val[:, 1:] == val[:, :-1]).any(1))[0].tolist()
            for i in tied:
                out[j, a+i] = np.argsort(dist[i].numpy(), kind="stable")[:K]
        del dist
        if b % 16384 == 0 or b == len(x):
            print("精确双口径 kNN", b, "/", len(x))
    assert not np.any(out == np.arange(len(x))[None, :, None])
    assert (samples[out[1]] != samples[:, None]).all()
    # 用独立的直接距离计算抽查，包括同样本排除。
    ix = np.linspace(0, len(x)-1, 25, dtype=int)
    matrix = cdist(space[ix], space)
    matrix[np.arange(len(ix)), ix] = np.inf
    for j in (0, 1):
        if j:
            matrix[samples[ix, None] == samples[None, :]] = np.inf
        check = np.sort(matrix, axis=1)[:, :K]
        np.testing.assert_allclose(np.take_along_axis(matrix, out[j, ix], axis=1),
                                   check, rtol=1e-9, atol=1e-10)
    return out


def vote(ids, codes):
    # 等票多数表决。最高票并列时选并列类中最近的邻居所代表的类别。
    labels = codes[ids]
    counts = np.zeros((len(ids), int(codes.max())+1), np.int16)
    i = np.arange(len(ids))
    for col in labels.T:
        counts[i, col] += 1
    winners = np.take_along_axis(counts, labels, axis=1)
    result = labels[i, winners.argmax(1)]
    return result, int(((counts == counts.max(1)[:, None]).sum(1) > 1).sum())
