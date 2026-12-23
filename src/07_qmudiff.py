"""07_qmudiff.py — Q-MuDiff ornekleme ve varyantlari (plan bolum 9-10, 11-12).

Modlar:
  b2_uncond   kosulsuz EDM (+ sonradan filtre)
  b3_cfg      uc hedefli EDM + CFG                      (ana karsilastirma)
  b4_fixed    CFG + sabit agirlikli (MGDA'siz) yonlendirme
  qmudiff     CFG + MGDA + belirsizlik + fizik
  abl_nomgda / abl_nounc / abl_nophys / abl_noneq / abl_1t / abl_2t
Cikti: results/<mode>_seed<k>.npz  (Z, R, hedefler, kosullar, log)
"""
import argparse, json, os, sys, time
import numpy as np
import torch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qmudiff.data import (load_npz, Stats, TARGETS, ELEMENTS,       # noqa: E402
                          sample_n_atoms)
from qmudiff.diffusion import Diffusion                              # noqa: E402
from qmudiff.surrogate import PropertyNet, Ensemble, EnergyNet       # noqa: E402
from qmudiff.guidance import QMuDiffGuidance                         # noqa: E402

MODES = {
    # mode:        (w_cfg, guidance, mgda, unc, phys)
    "b2_uncond":   (0.0, False, False, False, False),
    "b3_cfg":      (2.0, False, False, False, False),
    "b4_fixed":    (2.0, True,  False, True,  True),
    "qmudiff":     (2.0, True,  True,  True,  True),
    "abl_nomgda":  (2.0, True,  False, True,  True),
    "abl_nounc":   (2.0, True,  True,  False, True),
    "abl_nophys":  (2.0, True,  True,  True,  False),
    "abl_noneq":   (2.0, True,  True,  True,  True),   # enerji agi: denge-only
    "abl_sub":     (2.0, True,  True,  True,  True),   # --target-mask ile 1-2 hedef
}


def load_models(models_dir, ckpt, dev, energy_ckpt="energy.pt"):
    s = torch.load(os.path.join(models_dir, "surrogate_ens.pt"), map_location=dev,
                   weights_only=False)
    ens = Ensemble([PropertyNet(hid=s["hid"], n_layers=s["layers"])
                    for _ in range(s["k"])])
    ens.load_state_dict(s["state"]); ens.to(dev).eval()
    for p in ens.parameters():
        p.requires_grad_(False)

    e = torch.load(os.path.join(models_dir, energy_ckpt), map_location=dev,
                   weights_only=False)
    en = EnergyNet(hid=e["hid"], n_layers=e["layers"])
    en.load_state_dict(e["state"]); en.to(dev).eval()
    for p in en.parameters():
        p.requires_grad_(False)

    c = torch.load(os.path.join(models_dir, ckpt), map_location=dev,
                   weights_only=False)
    dif = Diffusion(hid=c["hid"], n_layers=c["layers"], T=c["T"],
                    x_scale=c.get("x_scale", 1.0), h_scale=c.get("h_scale", 0.25))
    dif.load_state_dict(c.get("ema") or c["state"]); dif.to(dev).eval()
    return ens, en, dif


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", required=True, choices=list(MODES))
    ap.add_argument("--ckpt", default="edm_cond.pt")
    ap.add_argument("--models", default="models")
    ap.add_argument("--splits", default="data/splits")
    ap.add_argument("--targets", default="configs/targets.json")
    ap.add_argument("--out", default="results")
    ap.add_argument("--n-per-target", type=int, default=20)
    ap.add_argument("--steps", type=int, default=100)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--eta", type=float, default=0.5)
    ap.add_argument("--beta", type=float, default=0.5)
    ap.add_argument("--lam-f", type=float, default=0.2)
    ap.add_argument("--lam-d", type=float, default=2.0)
    ap.add_argument("--batch", type=int, default=20)
    ap.add_argument("--n-targets", type=int, default=0, help="0 = hepsi")
    ap.add_argument("--energy-ckpt", default="energy.pt")
    ap.add_argument("--tag", default="")
    ap.add_argument("--t-max", type=float, default=0.7,
                    help="yonlendirmenin uygulandigi en yuksek gurultu duzeyi")
    ap.add_argument("--t-min", type=float, default=0.02)
    ap.add_argument("--target-mask", default="1,1,1",
                    help="hangi hedeflerin yonlendirmede kullanilacagi (ablasyon v)")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    dev = "cuda" if torch.cuda.is_available() else "cpu"
    torch.manual_seed(args.seed)
    rng = np.random.default_rng(args.seed)

    w, use_g, mgda, unc, phys = MODES[args.mode]
    st = Stats.load(os.path.join(args.splits, "stats.json"))
    dmin = np.load(os.path.join(args.splits, "dmin.npy"))
    cfg = json.load(open(args.targets))
    tg = np.array(cfg["targets"], np.float32)
    labels = np.array(cfg["labels"])
    delta = np.array(cfg["delta"], np.float32)
    if args.n_targets:
        tg, labels = tg[:args.n_targets], labels[:args.n_targets]
    tmask = np.array([int(v) for v in args.target_mask.split(",")], bool)
    ens, en, dif = load_models(args.models, args.ckpt, dev, args.energy_ckpt)

    # Tum (hedef, aday) ciftleri tek listede; CPU'da buyuk batch cok daha verimli
    # oldugundan farkli hedefler ayni batch'te islenir (kosul vektoru aday basina).
    jobs = [(ti, k) for ti in range(len(tg)) for k in range(args.n_per_target)]
    Zs, Rs, Cs, Ls, Ns, Ts = [], [], [], [], [], []
    t0 = time.time()
    for s in range(0, len(jobs), args.batch):
        chunk = jobs[s:s + args.batch]
        B = len(chunk)
        idx = np.array([j[0] for j in chunk])
        c_raw = tg[idx]
        n_atoms = np.clip(sample_n_atoms(st, B, rng), 4, None)
        c = torch.tensor(c_raw, device=dev)
        cn = st.norm_y(c)
        guide = None
        if use_g:
            guide = QMuDiffGuidance(
                ens, en if phys else None, st, c, delta, dmin,
                beta=args.beta, lam_F=args.lam_f, lam_d=args.lam_d,
                eta0=args.eta, use_mgda=mgda, use_unc=unc, use_phys=phys,
                target_mask=tmask, t_max=args.t_max, t_min=args.t_min)
        x, h, mask, info = dif.sample(n_atoms, cn, w=w, steps=args.steps,
                                      device=dev, guidance=guide)
        ti_idx = h.argmax(-1).cpu().numpy()
        Z = np.array(ELEMENTS, np.int16)[ti_idx] * mask.cpu().numpy().astype(int)
        Zs.append(Z.astype(np.int16)); Rs.append(x.detach().cpu().numpy())
        Cs.append(c_raw); Ls += list(labels[idx])
        Ns.append(np.array(n_atoms)); Ts += list(idx)
        print(f"  {min(s+B, len(jobs))}/{len(jobs)} aday  "
              f"{time.time()-t0:.0f}s", flush=True)

    nmax = max(z.shape[1] for z in Zs)
    pad = lambda a, n: np.pad(a, [(0, 0), (0, n - a.shape[1])] +    # noqa: E731
                              ([(0, 0)] if a.ndim == 3 else []))
    Z = np.concatenate([pad(z, nmax) for z in Zs])
    R = np.concatenate([pad(r, nmax) for r in Rs])
    name = args.mode + (f"-{args.tag}" if args.tag else "")
    out = os.path.join(args.out, f"{name}_seed{args.seed}.npz")
    np.savez_compressed(out, Z=Z, R=R, c=np.concatenate(Cs),
                        region=np.array(Ls), n_atoms=np.concatenate(Ns),
                        target_idx=np.array(Ts), delta=delta,
                        mode=name, seed=args.seed,
                        gen_seconds=time.time() - t0)
    print(f"{out}: {len(Z)} aday, {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
