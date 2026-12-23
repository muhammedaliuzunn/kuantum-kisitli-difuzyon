"""Q-MuDiff yonlendirmesi: cok hedefli (MGDA) + belirsizlik + fiziksel kisitlar.

Plan bolum 9-10:
  l_k   = [max(0, |y_k - c_k|/delta_k - 1)]^2 + beta * sigma_k / delta_k
  a*    = argmin ||sum_k a_k grad l_k||^2,  a_k >= 0, sum a_k = 1      (MGDA)
  Lphys = lambda_F * sum_i ||F_i||^2 / N + lambda_d * sum_{i<j} max(0, dmin_ij - d_ij)^2
  m'_t  = m_t - eta_t [ sum_k a*_k grad l_k + grad Lphys ]
"""
import numpy as np
import torch

from .data import ELEMENTS, NTYPE


# ----------------------------------------------------------------- MGDA
def mgda_weights(grads, iters=30):
    """Min-norm nokta (Frank-Wolfe, Sener & Koltun 2018). grads: (K, D) tensor."""
    K = grads.shape[0]
    if K == 1:
        return grads.new_ones(1)
    G = grads @ grads.T                                   # (K,K) Gram
    a = grads.new_full((K,), 1.0 / K)
    for _ in range(iters):
        Ga = G @ a
        t = int(torch.argmin(Ga))
        e = torch.zeros_like(a); e[t] = 1.0
        d = e - a
        dGd = float(d @ G @ d)
        if dGd < 1e-12:
            break
        gamma = float(-(a @ G @ d) / dGd)
        gamma = min(max(gamma, 0.0), 1.0)
        if gamma < 1e-8:
            break
        a = a + gamma * d
    return a.clamp(min=0) / a.clamp(min=0).sum().clamp(min=1e-12)


# -------------------------------------------------- minimum mesafe tablosu
def pair_min_distances(data, idx, quantile=0.02, scale=0.9):
    """Element cifti basina izin verilen en kisa mesafe (dogrulama verisinden)."""
    Z, R, M = data["Z"][idx], data["R"][idx], data["mask"][idx]
    acc = {}
    for z, r, m in zip(Z, R, M):
        k = int(m.sum())
        d = np.linalg.norm(r[:k, None] - r[None, :k], axis=-1)
        iu = np.triu_indices(k, 1)
        for i, j, dd in zip(iu[0], iu[1], d[iu]):
            key = tuple(sorted((int(z[i]), int(z[j]))))
            acc.setdefault(key, []).append(float(dd))
    out = np.zeros((NTYPE, NTYPE), np.float32)
    zi = {z: i for i, z in enumerate(ELEMENTS)}
    default = 0.9
    for a in range(NTYPE):
        for b in range(NTYPE):
            key = tuple(sorted((ELEMENTS[a], ELEMENTS[b])))
            v = acc.get(key)
            out[a, b] = scale * float(np.quantile(v, quantile)) if v else default
    return out


# --------------------------------------------------------------- guidance
class QMuDiffGuidance:
    """Ters difuzyon sirasinda koordinat ortalamasina uygulanan duzeltme."""

    def __init__(self, ensemble, energy_net, stats, c_raw, delta, dmin_table,
                 beta=0.5, lam_F=1.0, lam_d=1.0, eta0=0.5, grad_clip=0.5,
                 use_mgda=True, use_unc=True, use_phys=True, t_max=0.9, t_min=0.0,
                 force_on_eq=True, target_mask=None):
        self.ens, self.en, self.s = ensemble, energy_net, stats
        self.c_raw = c_raw                                   # (B,3) fiziksel birim
        self.delta = delta                                   # (3,) fiziksel birim
        self.dmin = torch.tensor(dmin_table)
        self.beta, self.lam_F, self.lam_d = beta, lam_F, lam_d
        self.eta0, self.grad_clip = eta0, grad_clip
        self.use_mgda, self.use_unc, self.use_phys = use_mgda, use_unc, use_phys
        self.t_max, self.t_min = t_max, t_min
        self.force_on_eq = force_on_eq
        # ablasyon (v): yalnizca bir/iki hedefi yonlendir (kosullandirma yine ucu de verir)
        self.tmask = np.ones(len(delta), bool) if target_mask is None \
            else np.asarray(target_mask, bool)
        self.log = []

    def _targets_losses(self, x, h, mask):
        """Her hedef icin ayri kayip (B,) listesi; standardize->fiziksel donusum."""
        yn, sn = self.ens(h, x, mask)
        y = self.s.denorm_y(yn)
        sd = torch.tensor(self.s.y_std, device=y.device)
        sig = sn * sd
        d = torch.tensor(self.delta, device=y.device)
        out = []
        for k in range(y.shape[1]):
            if not self.tmask[k]:
                continue
            viol = (torch.abs(y[:, k] - self.c_raw[:, k]) / d[k] - 1).clamp(min=0) ** 2
            if self.use_unc:
                viol = viol + self.beta * sig[:, k] / d[k]
            out.append(viol)
        return out, y.detach(), sig.detach()

    def _phys_loss(self, x, h, mask):
        B, N, _ = x.shape
        n = mask.sum(1).clamp(min=1)
        loss = x.new_zeros(B)
        if self.force_on_eq and self.en is not None:
            e, f = self.en(h, x, mask, forces=True)
            loss = loss + self.lam_F * ((f ** 2).sum(-1) * mask).sum(1) / n
        # atom cakismasi: element cifti esikleri
        tidx = h.argmax(-1)                                   # (B,N)
        dmin = self.dmin.to(x.device)[tidx.unsqueeze(2), tidx.unsqueeze(1)]
        d = torch.cdist(x, x) + torch.eye(N, device=x.device) * 1e3
        pm = mask.unsqueeze(1) * mask.unsqueeze(2)
        pen = ((dmin - d).clamp(min=0) ** 2 * pm).sum((1, 2)) / 2
        return loss + self.lam_d * pen

    def __call__(self, x0, h0, mask, t):
        if t > self.t_max or t < self.t_min:
            return None, {}
        x = x0.detach().clone().requires_grad_(True)
        h = h0.detach()
        losses, y, sig = self._targets_losses(x, h, mask)
        grads = []
        for lk in losses:
            g, = torch.autograd.grad(lk.sum(), x, retain_graph=True,
                                     create_graph=False, allow_unused=False)
            grads.append(g)
        G = torch.stack(grads)                                # (K,B,N,3)
        B = x.shape[0]
        if self.use_mgda:
            a = torch.stack([mgda_weights(G[:, b].reshape(G.shape[0], -1))
                             for b in range(B)])              # (B,K)
        else:
            a = x.new_full((B, G.shape[0]), 1.0 / G.shape[0])
        gx = (a.T.view(G.shape[0], B, 1, 1) * G).sum(0)
        if self.use_phys:
            xp = x0.detach().clone().requires_grad_(True)
            lp = self._phys_loss(xp, h, mask)
            gp, = torch.autograd.grad(lp.sum(), xp)
            gx = gx + gp
        # merkez cikar + norm sinirla
        gx = gx * mask.unsqueeze(-1)
        gx = gx - (gx * mask.unsqueeze(-1)).sum(1, keepdim=True) / mask.sum(1).view(-1, 1, 1)
        gx = gx * mask.unsqueeze(-1)
        nrm = gx.flatten(1).norm(dim=1).clamp(min=1e-12)
        scale = (self.grad_clip / nrm).clamp(max=1.0).view(-1, 1, 1)
        eta = self.eta0 * (1.0 - t) ** 0.5 + 1e-8             # dusuk gurultude daha guclu
        step = eta * gx * scale
        info = {"y": y.cpu().numpy(), "sigma": sig.cpu().numpy(),
                "alpha": a.detach().cpu().numpy(),
                "grad_norm": float(nrm.mean()),
                "stalled": bool(float(nrm.mean()) < 1e-6)}
        self.log.append({"t": t, "grad_norm": info["grad_norm"]})
        return step, info
