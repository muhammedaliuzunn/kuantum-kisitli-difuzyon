"""Veri yukleme, normalizasyon ve torch Dataset (plan bolum 4)."""
import json
import numpy as np
import torch
from torch.utils.data import Dataset

ELEMENTS = [1, 6, 7, 8, 16, 17]          # H, C, N, O, S, Cl (QM7-X kapsami)
SYMBOL = {1: "H", 6: "C", 7: "N", 8: "O", 16: "S", 17: "Cl"}
Z2IDX = {z: i for i, z in enumerate(ELEMENTS)}
NTYPE = len(ELEMENTS)
TARGETS = ("g", "mu", "alpha")


def load_npz(path):
    d = np.load(path, allow_pickle=True)
    return {k: d[k] for k in d.files}


def z_to_onehot(Z):
    """(B,N) atom numarasi -> (B,N,NTYPE) one-hot (0 = padding -> tum sifir)."""
    out = np.zeros(Z.shape + (NTYPE,), np.float32)
    for z, i in Z2IDX.items():
        out[..., i] = (Z == z)
    return out


class Stats:
    """Normalizasyon istatistikleri YALNIZCA egitim bolumunden ogrenilir."""

    def __init__(self, d=None):
        self.__dict__.update(d or {})

    @classmethod
    def fit(cls, data, idx):
        y = np.stack([data[k][idx] for k in TARGETS], 1)
        e = data["eAT"][idx]
        r = data["R"][idx]
        m = data["mask"][idx]
        return cls(dict(
            y_mean=y.mean(0).tolist(), y_std=(y.std(0) + 1e-8).tolist(),
            e_mean=float(e.mean()), e_std=float(e.std() + 1e-8),
            x_std=float(np.sqrt((r ** 2).sum(-1)[m > 0].mean() / 3)),
            n_hist=np.bincount(data["n_atoms"][idx]).tolist()))

    def save(self, p):
        json.dump(self.__dict__, open(p, "w"), indent=2)

    @classmethod
    def load(cls, p):
        return cls(json.load(open(p)))

    def norm_y(self, y):
        mu = torch.tensor(self.y_mean, device=y.device)
        sd = torch.tensor(self.y_std, device=y.device)
        return (y - mu) / sd

    def denorm_y(self, y):
        mu = torch.tensor(self.y_mean, device=y.device)
        sd = torch.tensor(self.y_std, device=y.device)
        return y * sd + mu


class QM7XSet(Dataset):
    def __init__(self, data, idx, stats, with_forces=False):
        self.d = data
        self.idx = np.asarray(idx)
        self.s = stats
        self.wf = with_forces

    def __len__(self):
        return len(self.idx)

    def __getitem__(self, i):
        j = self.idx[i]
        d = self.d
        item = {
            "h": torch.from_numpy(z_to_onehot(d["Z"][j])),
            "x": torch.from_numpy(d["R"][j].astype(np.float32)),
            "mask": torch.from_numpy(d["mask"][j]),
            "y": torch.tensor([d[k][j] for k in TARGETS], dtype=torch.float32),
            "e": torch.tensor(float(d["eAT"][j])),
            "n": torch.tensor(int(d["n_atoms"][j])),
            "is_eq": torch.tensor(float(d["is_eq"][j])),
        }
        if self.wf:
            item["F"] = torch.from_numpy(d["F"][j].astype(np.float32))
        return item


def sample_n_atoms(stats, k, rng):
    h = np.array(stats.n_hist, float)
    p = h / h.sum()
    return rng.choice(len(p), size=k, p=p)
