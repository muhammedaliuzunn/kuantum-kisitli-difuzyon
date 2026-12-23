"""06_train_edm.py — kosullu E(3)-esdegisimli difuzyon egitimi (plan bolum 7-8).

Egitim verisi varsayilan olarak DENGE yapilari (uretim modelinin ana verisi).
--include-noneq ile denge disi yapilar da eklenir (ablasyon iv).
Kosul: c = (g, mu, alpha) standardize; %10 olasilikla maskelenir -> CFG.
"""
import argparse, json, os, sys, time
import numpy as np
import torch
from torch.utils.data import DataLoader

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qmudiff.data import load_npz, Stats, QM7XSet          # noqa: E402
from qmudiff.diffusion import Diffusion                    # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="data/qm7x_small.npz")
    ap.add_argument("--splits", default="data/splits")
    ap.add_argument("--out", default="models")
    ap.add_argument("--tag", default="edm_cond")
    ap.add_argument("--hid", type=int, default=128)
    ap.add_argument("--layers", type=int, default=6)
    ap.add_argument("--T", type=int, default=1000)
    ap.add_argument("--batch", type=int, default=32)
    ap.add_argument("--lr", type=float, default=1e-4)
    ap.add_argument("--steps", type=int, default=20000)
    ap.add_argument("--p-uncond", type=float, default=0.1)
    ap.add_argument("--unconditional", action="store_true",
                    help="B2: kosulsuz EDM (p_uncond=1)")
    ap.add_argument("--include-noneq", action="store_true")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--ema", type=float, default=0.999)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    torch.manual_seed(args.seed)
    dev = "cuda" if torch.cuda.is_available() else "cpu"

    d = load_npz(args.data)
    sp = dict(np.load(os.path.join(args.splits, "splits.npz")))
    st = Stats.load(os.path.join(args.splits, "stats.json"))
    key = "train" if args.include_noneq else "train_eq"
    tr = QM7XSet(d, sp[key], st)
    va = QM7XSet(d, sp["val_eq"], st)
    print(f"egitim yapilari: {len(tr)} ({key})")
    dl = DataLoader(tr, batch_size=args.batch, shuffle=True, drop_last=True)

    model = Diffusion(hid=args.hid, n_layers=args.layers, T=args.T,
                      x_scale=st.x_std, h_scale=0.25).to(dev)
    print(f"x_scale={model.x_scale:.4f} h_scale={model.h_scale}")
    ema = {k: v.detach().clone() for k, v in model.state_dict().items()}
    opt = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=1e-12)
    p_unc = 1.0 if args.unconditional else args.p_uncond

    step, t0, hist = 0, time.time(), []
    while step < args.steps:
        for b in dl:
            c = st.norm_y(b["y"].to(dev))
            loss, info = model.loss(b["x"].to(dev) / model.x_scale,
                                    b["h"].to(dev) * model.h_scale, c,
                                    b["mask"].to(dev), p_uncond=p_unc)
            opt.zero_grad(); loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 10.0)
            opt.step(); step += 1
            with torch.no_grad():
                for k, v in model.state_dict().items():
                    if v.dtype.is_floating_point:
                        ema[k].mul_(args.ema).add_(v, alpha=1 - args.ema)
                    else:
                        ema[k].copy_(v)
            if step % 200 == 0:
                hist.append({"step": step, "loss": loss.item(), **info})
                print(f"  step {step}/{args.steps} loss {loss.item():.4f} "
                      f"(x {info['loss_x']:.3f} h {info['loss_h']:.3f}) "
                      f"{time.time()-t0:.0f}s", flush=True)
            if step % 2000 == 0 or step >= args.steps:
                torch.save({"state": model.state_dict(), "ema": ema,
                            "hid": args.hid, "layers": args.layers, "T": args.T,
                            "x_scale": model.x_scale, "h_scale": model.h_scale,
                            "args": vars(args)},
                           os.path.join(args.out, f"{args.tag}.pt"))
            if step >= args.steps:
                break

    # dogrulama kaybi
    model.eval()
    vl = DataLoader(va, batch_size=64)
    tot, n = 0.0, 0
    with torch.no_grad():
        for b in vl:
            c = st.norm_y(b["y"].to(dev))
            l, _ = model.loss(b["x"].to(dev) / model.x_scale,
                              b["h"].to(dev) * model.h_scale, c,
                              b["mask"].to(dev), p_uncond=p_unc)
            tot += l.item() * len(c); n += len(c)
    json.dump({"val_loss": tot / n, "hist": hist, "train_s": time.time() - t0,
               "n_train": len(tr)},
              open(os.path.join(args.out, f"{args.tag}_log.json"), "w"), indent=2)
    print("val_loss", tot / n)


if __name__ == "__main__":
    main()
