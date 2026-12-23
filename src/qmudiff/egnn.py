"""E(n)-esdegisimli graf sinir agi (EGNN, Satorras ve ark. 2021) - yogun/maskeli uygulama.

Padding maskeli (B, N, ...) tensorlerle calisir; tum molekuller ayni N'e doldurulur.
Plan bolum 7: m_ij = phi_e(h_i, h_j, |r_i-r_j|^2, t, c);  r'_i = r_i + sum_j (r_i-r_j) phi_x(m_ij)
"""
import torch
import torch.nn as nn


def masked_mean_center(x, mask):
    """Agirliksiz merkezi cikar (yalnizca gercek atomlar uzerinden)."""
    m = mask.unsqueeze(-1)
    n = mask.sum(1, keepdim=True).clamp(min=1).unsqueeze(-1)
    c = (x * m).sum(1, keepdim=True) / n
    return (x - c) * m


class EGNNLayer(nn.Module):
    def __init__(self, hid, edge_extra=0, act=nn.SiLU, update_coords=True,
                 coords_scale=1.0):
        super().__init__()
        self.update_coords = update_coords
        self.coords_scale = coords_scale
        self.edge_mlp = nn.Sequential(
            nn.Linear(2 * hid + 1 + edge_extra, hid), act(),
            nn.Linear(hid, hid), act())
        self.node_mlp = nn.Sequential(
            nn.Linear(2 * hid, hid), act(), nn.Linear(hid, hid))
        self.att = nn.Sequential(nn.Linear(hid, 1), nn.Sigmoid())
        if update_coords:
            last = nn.Linear(hid, 1, bias=False)
            nn.init.xavier_uniform_(last.weight, gain=0.001)
            self.coord_mlp = nn.Sequential(
                nn.Linear(hid, hid), act(), last)

    def forward(self, h, x, mask, edge_extra=None):
        B, N, _ = h.shape
        adj = mask.unsqueeze(1) * mask.unsqueeze(2)                   # (B,N,N)
        adj = adj * (1 - torch.eye(N, device=h.device)).unsqueeze(0)
        diff = x.unsqueeze(2) - x.unsqueeze(1)                        # (B,N,N,3)
        d2 = (diff ** 2).sum(-1, keepdim=True)                        # (B,N,N,1)
        hi = h.unsqueeze(2).expand(B, N, N, h.size(-1))
        hj = h.unsqueeze(1).expand(B, N, N, h.size(-1))
        feats = [hi, hj, d2]
        if edge_extra is not None:
            feats.append(edge_extra.unsqueeze(1).unsqueeze(1).expand(B, N, N, -1)
                         if edge_extra.dim() == 2 else edge_extra)
        m = self.edge_mlp(torch.cat(feats, -1)) * adj.unsqueeze(-1)
        m = m * self.att(m)
        if self.update_coords:
            # normalize ederek sayisal kararlilik (EDM'deki gibi)
            w = self.coord_mlp(m) * adj.unsqueeze(-1)
            # +eps: i==j icin d2=0 oldugundan sqrt'in gradyani sonsuz olur -> NaN
            dx = (diff / ((d2 + 1e-8).sqrt() + 1.0) * w).sum(2) * self.coords_scale
            x = x + dx * mask.unsqueeze(-1)
            x = masked_mean_center(x, mask)
        agg = m.sum(2)
        h = h + self.node_mlp(torch.cat([h, agg], -1))
        h = h * mask.unsqueeze(-1)
        return h, x


class EGNN(nn.Module):
    """Genel govde. in_node_nf -> hid; ctx_nf global kosul (zaman + hedefler)."""

    def __init__(self, in_node_nf, hid=128, n_layers=6, ctx_nf=0,
                 update_coords=True, out_node_nf=None):
        super().__init__()
        self.embed = nn.Linear(in_node_nf + ctx_nf, hid)
        self.layers = nn.ModuleList([
            EGNNLayer(hid, edge_extra=ctx_nf, update_coords=update_coords)
            for _ in range(n_layers)])
        self.out_node_nf = out_node_nf
        if out_node_nf:
            self.out = nn.Sequential(nn.Linear(hid, hid), nn.SiLU(),
                                     nn.Linear(hid, out_node_nf))

    def forward(self, node_feat, x, mask, ctx=None):
        B, N, _ = node_feat.shape
        if ctx is not None:
            nf = torch.cat([node_feat, ctx.unsqueeze(1).expand(B, N, -1)], -1)
        else:
            nf = node_feat
        h = self.embed(nf) * mask.unsqueeze(-1)
        x0 = x
        for layer in self.layers:
            h, x = layer(h, x, mask, edge_extra=ctx)
        hout = self.out(h) * mask.unsqueeze(-1) if self.out_node_nf else h
        return hout, x - x0          # koordinat farki (gurultu tahmini icin)
