"""Kuantum ozellik ve enerji/kuvvet tahmincileri (plan bolum 5-6)."""
import torch
import torch.nn as nn

from .egnn import EGNN
from .data import NTYPE


class PropertyNet(nn.Module):
    """Cok gorevli EGNN: y_hat = (g, mu, alpha) standardize uzayda, + eH/eL yardimci."""

    def __init__(self, hid=128, n_layers=4, n_targets=3, aux=2):
        super().__init__()
        self.body = EGNN(NTYPE, hid=hid, n_layers=n_layers, update_coords=False)
        self.head = nn.Sequential(nn.Linear(hid, hid), nn.SiLU(),
                                  nn.Linear(hid, n_targets + aux))
        self.n_targets = n_targets

    def forward(self, h, x, mask):
        hh, _ = self.body(h, x, mask)
        pooled = (hh * mask.unsqueeze(-1)).sum(1) / mask.sum(1, keepdim=True).clamp(min=1)
        out = self.head(pooled)
        return out[:, :self.n_targets], out[:, self.n_targets:]


class EnergyNet(nn.Module):
    """Atomik katkilarin toplami olarak enerji; kuvvet = -dE/dr (konservatif)."""

    def __init__(self, hid=128, n_layers=4):
        super().__init__()
        self.body = EGNN(NTYPE, hid=hid, n_layers=n_layers, update_coords=False)
        self.head = nn.Sequential(nn.Linear(hid, hid), nn.SiLU(), nn.Linear(hid, 1))

    def energy(self, h, x, mask):
        hh, _ = self.body(h, x, mask)
        e_at = self.head(hh).squeeze(-1) * mask
        return e_at.sum(1)

    def forward(self, h, x, mask, forces=True):
        if forces:
            x = x.requires_grad_(True)
            e = self.energy(h, x, mask)
            f = -torch.autograd.grad(e.sum(), x, create_graph=self.training)[0]
            return e, f * mask.unsqueeze(-1)
        return self.energy(h, x, mask), None


class Ensemble(nn.Module):
    """Deep ensemble: ortalama = tahmin, uyeler arasi std = epistemik belirsizlik."""

    def __init__(self, members):
        super().__init__()
        self.members = nn.ModuleList(members)

    def forward(self, h, x, mask):
        ys = torch.stack([m(h, x, mask)[0] for m in self.members])   # (K,B,T)
        return ys.mean(0), ys.std(0, unbiased=False)
