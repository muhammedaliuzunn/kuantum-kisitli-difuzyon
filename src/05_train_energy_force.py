"""05_train_energy_force.py — enerji + kuvvet ogrenimi (plan bolum 6).

Enerji hedefi: eAT (atomizasyon enerjisi) — bilesimden gelen atomik referans enerjiler
zaten cikarilmistir, boylece farkli bilesimler karsilastirilabilir.
Kuvvet konservatiftir: F = -dE/dr.  L = lam_E * L_E + lam_F * L_F
Egitimde denge VE denge disi yapilar birlikte kullanilir (plan: fiziksel ogrenme).
"""
import argparse, json, os, sys, time
import numpy as np
import torch
from torch.utils.data import DataLoader

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qmudiff.data import load_npz, Stats, QM7XSet          # noqa: E402
from qmudiff.surrogate import EnergyNet                    # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="data/qm7x_small.npz")
    ap.add_argument("--splits", default="data/splits")
    ap.add_argument("--out", default="models")
    ap.add_argument("--hid", type=int, default=128)
    ap.add_argument("--layers", type=int, default=4)
    ap.add_argument("--batch", type=int, default=32)
    ap.add_argument("--lr", type=float, default=1e-3)
    ap.add_argument("--steps", type=int, default=4000)
    ap.add_argument("--lam-e", type=float, default=1.0)
    ap.add_argument("--lam-f", type=float, default=10.0)
    ap.add_argument("--eq-only", action="store_true",
                    help="ablasyon (iv): denge disi yapilar olmadan egit")
    ap.add_argument("--tag", default="energy")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    dev = "cuda" if torch.cuda.is_available() else "cpu"

    d = load_npz(args.data)
    sp = dict(np.load(os.path.join(args.splits, "splits.npz")))
    st = Stats.load(os.path.join(args.splits, "stats.json"))
    key = "train_eq" if args.eq_only else "train"
    tr = QM7XSet(d, sp[key], st, with_forces=True)
    print(f"egitim yapilari: {len(tr)} ({key})")
    va = QM7XSet(d, sp["val"], st, with_forces=True)
    dl = DataLoader(tr, batch_size=args.batch, shuffle=True, drop_last=True)

    net = EnergyNet(hid=args.hid, n_layers=args.layers).to(dev)
    opt = torch.optim.AdamW(net.parameters(), lr=args.lr)
    sch = torch.optim.lr_scheduler.OneCycleLR(opt, args.lr, total_steps=args.steps,
                                              pct_start=0.1)
    es = st.e_std
    step, t0 = 0, time.time()
    while step < args.steps:
        for b in dl:
            h, x, m = b["h"].to(dev), b["x"].to(dev), b["mask"].to(dev)
            e_t = ((b["e"].to(dev) - st.e_mean) / es)
            f_t = b["F"].to(dev) / es
            e, f = net(h, x, m, forces=True)
            le = torch.nn.functional.mse_loss(e, e_t)
            lf = (((f - f_t) ** 2).sum(-1) * m).sum() / (3 * m.sum())
            loss = args.lam_e * le + args.lam_f * lf
            opt.zero_grad(); loss.backward()
            torch.nn.utils.clip_grad_norm_(net.parameters(), 10.0)
            opt.step(); sch.step(); step += 1
            if step % 200 == 0:
                print(f"  step {step}/{args.steps} E {le.item():.4f} F {lf.item():.4f} "
                      f"{time.time()-t0:.0f}s", flush=True)
            if step >= args.steps:
                break

    # dogrulama (eV ve eV/A cinsinden)
    net.eval()
    ae, af, n = 0.0, 0.0, 0
    vl = DataLoader(va, batch_size=64)
    for b in vl:
        h, x, m = b["h"].to(dev), b["x"].to(dev), b["mask"].to(dev)
        e, f = net(h, x, m, forces=True)
        e = e.detach() * es + st.e_mean
        f = f.detach() * es
        ae += (e - b["e"].to(dev)).abs().sum().item()
        af += ((f - b["F"].to(dev)).abs().sum(-1) * m).sum().item() / 3
        n += len(e)
    rep = {"val_E_MAE_eV": ae / n, "val_F_MAE_eV_per_A": af / n,
           "steps": args.steps, "train_key": key, "train_s": round(time.time() - t0, 1)}
    torch.save({"state": net.state_dict(), "hid": args.hid, "layers": args.layers,
                "e_mean": st.e_mean, "e_std": es}, os.path.join(args.out, f"{args.tag}.pt"))
    json.dump(rep, open(os.path.join(args.out, f"{args.tag}_metrics.json"), "w"), indent=2)
    print(json.dumps(rep, indent=2))


if __name__ == "__main__":
    main()
