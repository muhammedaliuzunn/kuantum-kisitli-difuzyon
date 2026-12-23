"""Kosullu E(3)-esdegisimli difuzyon (EDM tabanli, plan bolum 7-8).

Koordinatlar icin merkezden arindirilmis Gauss gurultusu (zero-CoM altuzayi),
atom turleri icin surekli one-hot difuzyonu; son adimda argmax ile ayriklastirma.
Classifier-free guidance (CFG) icin kosul rastgele maskelenir.
"""
import math
import torch
import torch.nn as nn

from .egnn import EGNN, masked_mean_center
from .data import NTYPE


def cosine_alpha_bar(T, s=0.008):
    t = torch.arange(T + 1, dtype=torch.float64) / T
    f = torch.cos((t + s) / (1 + s) * math.pi / 2) ** 2
    ab = (f / f[0]).clamp(1e-5, 1.0)
    return ab.float()


def timestep_embedding(t, dim):
    half = dim // 2
    freqs = torch.exp(-math.log(10000) * torch.arange(half, device=t.device) / half)
    a = t.float().unsqueeze(-1) * freqs.unsqueeze(0)
    return torch.cat([torch.cos(a), torch.sin(a)], -1)


class Diffusion(nn.Module):
    def __init__(self, hid=128, n_layers=6, T=1000, ctx=64, n_cond=3,
                 x_scale=1.0, h_scale=0.25):
        super().__init__()
        self.T = T
        # EDM'deki gibi girdi olcekleme: koordinatlar egitim std'sine, one-hot
        # ozellikler daha kucuk bir olcege indirilir; boylece t=T'de veri
        # dagilimi N(0,I)'ya yakin olur ve x0 = (xt - ...)/sqrt(abar) patlamaz.
        self.x_scale = float(x_scale)
        self.h_scale = float(h_scale)
        # normalize birimde makul koordinat araligi: egitim verisinde
        # max |koordinat| = 3.47 (merkez cikarilmis, x_scale ile bolunmus)
        self.x_clip = 5.0
        self.ab_floor = 0.01
        self.t_dim = ctx
        self.cond_mlp = nn.Sequential(nn.Linear(n_cond, ctx), nn.SiLU(),
                                      nn.Linear(ctx, ctx))
        self.null = nn.Parameter(torch.zeros(ctx))
        self.ctx_mlp = nn.Sequential(nn.Linear(2 * ctx, ctx), nn.SiLU(),
                                     nn.Linear(ctx, ctx))
        self.net = EGNN(NTYPE, hid=hid, n_layers=n_layers, ctx_nf=ctx,
                        update_coords=True, out_node_nf=NTYPE)
        ab = cosine_alpha_bar(T)
        self.register_buffer("ab", ab)                       # alpha_bar_0..T

    # ---------- yardimcilar ----------
    def noise_like(self, x, mask):
        return masked_mean_center(torch.randn_like(x) * mask.unsqueeze(-1), mask)

    def eps(self, x, h, t, c, cond_mask, mask):
        te = timestep_embedding(t.float() / self.T, self.t_dim)
        ce = self.cond_mlp(c) * cond_mask + self.null.unsqueeze(0) * (1 - cond_mask)
        ctx = self.ctx_mlp(torch.cat([te, ce], -1))
        eps_h, dx = self.net(h, x, mask, ctx)
        eps_x = masked_mean_center(dx, mask)
        return eps_x, eps_h * mask.unsqueeze(-1)

    def eps_cfg(self, x, h, t, c, mask, w):
        """Classifier-free guidance: eps = eps_u + w (eps_c - eps_u)."""
        if w == 0:
            return self.eps(x, h, t, c, torch.zeros_like(c[:, :1]), mask)
        ec_x, ec_h = self.eps(x, h, t, c, torch.ones_like(c[:, :1]), mask)
        if w == 1:
            return ec_x, ec_h
        eu_x, eu_h = self.eps(x, h, t, c, torch.zeros_like(c[:, :1]), mask)
        return eu_x + w * (ec_x - eu_x), eu_h + w * (ec_h - eu_h)

    # ---------- egitim ----------
    def loss(self, x0, h0, c, mask, p_uncond=0.1):
        B = x0.size(0)
        t = torch.randint(1, self.T + 1, (B,), device=x0.device)
        ab = self.ab[t].view(B, 1, 1)
        ex = self.noise_like(x0, mask)
        eh = torch.randn_like(h0) * mask.unsqueeze(-1)
        xt = ab.sqrt() * x0 + (1 - ab).sqrt() * ex
        ht = ab.sqrt() * h0 + (1 - ab).sqrt() * eh
        cm = (torch.rand(B, 1, device=x0.device) > p_uncond).float()
        px, ph = self.eps(xt, ht, t, c, cm, mask)
        d = mask.sum().clamp(min=1)
        lx = (((px - ex) ** 2).sum(-1) * mask).sum() / (3 * d)
        lh = (((ph - eh) ** 2).sum(-1) * mask).sum() / (NTYPE * d)
        return lx + lh, {"loss_x": lx.item(), "loss_h": lh.item()}

    # ---------- ornekleme ----------
    def x0_from_eps(self, xt, eps, ab):
        return (xt - (1 - ab).sqrt() * eps) / ab.sqrt()

    @torch.no_grad()
    def _step_stats(self, t, t_prev):
        ab_t, ab_p = self.ab[t], self.ab[t_prev]
        beta = 1 - ab_t / ab_p
        return ab_t, ab_p, beta

    def sample(self, n_atoms, c, w=2.0, steps=100, device="cpu", guidance=None,
               generator=None, return_traj=False):
        """guidance(x0_hat, h0_hat, mask, t) -> (grad_x, info) ; mean duzeltmesi icin."""
        B = len(n_atoms)
        N = int(max(n_atoms))
        mask = torch.zeros(B, N, device=device)
        for i, n in enumerate(n_atoms):
            mask[i, :int(n)] = 1
        x = masked_mean_center(torch.randn(B, N, 3, device=device,
                                           generator=generator) * mask.unsqueeze(-1), mask)
        h = torch.randn(B, N, NTYPE, device=device, generator=generator) * mask.unsqueeze(-1)
        # Cok kucuk abar bolgesinde (abar < ab_floor) tek bir strided adim
        # 1/sqrt(alpha) ile ~30x buyutme yapip tahmin hatasini patlatiyor.
        # Oradan baslamak yerine, sinyal orani ~%1 olan ilk adimdan baslanir;
        # x zaten saf gurultu oldugundan bu ihmal edilebilir bir yaklasimdir.
        t_start = int(torch.nonzero(self.ab >= self.ab_floor).max())
        ts = torch.linspace(t_start, 1, steps, device=device).long()
        info_last = {}
        for i, t in enumerate(ts):
            t_prev = ts[i + 1] if i + 1 < len(ts) else torch.tensor(0, device=device)
            tb = t.repeat(B)
            with torch.no_grad():
                ex, eh = self.eps_cfg(x, h, tb, c, mask, w)
            ab_t = self.ab[t].view(1, 1, 1)
            ab_p = self.ab[t_prev].view(1, 1, 1)
            # Ancestral (DDPM) adim: 1/sqrt(a) ile olceklenir, 1/sqrt(abar) ile DEGIL.
            # DDIM formu yuksek gurultude x0'i 1/sqrt(abar) kadar buyutup
            # tahmin hatasini patlatiyordu; bu form sayisal olarak kararlidir.
            alpha = (ab_t / ab_p).clamp(max=1.0)
            beta = 1 - alpha
            coef = beta / (1 - ab_t).sqrt()
            mean_x = (x - coef * ex) / alpha.sqrt()
            mean_h = (h - coef * eh) / alpha.sqrt()
            # temiz yapi tahmini (yonlendirme icin), veri araligina kirpilir
            x0 = masked_mean_center(
                self.x0_from_eps(x, ex, ab_t).clamp(-self.x_clip, self.x_clip), mask)
            h0 = self.x0_from_eps(h, eh, ab_t).clamp(-4, 4) * mask.unsqueeze(-1)
            if guidance is not None and t_prev > 0:
                # yonlendirme fiziksel birimde (Angstrom) calisir
                gx, info_last = guidance(x0 * self.x_scale, h0 / self.h_scale,
                                         mask, float(t) / self.T)
                if gx is not None:
                    mean_x = mean_x - gx / self.x_scale
            if t_prev > 0:
                var = (beta * (1 - ab_p) / (1 - ab_t)).clamp(min=0)
                zx = self.noise_like(torch.zeros_like(x), mask)
                zh = torch.randn_like(h) * mask.unsqueeze(-1)
                mean_x = mean_x + var.sqrt() * zx
                mean_h = mean_h + var.sqrt() * zh
            x = masked_mean_center(
                mean_x.clamp(-self.x_clip, self.x_clip), mask)
            h = mean_h * mask.unsqueeze(-1)
        return x * self.x_scale, h / self.h_scale, mask, info_last
