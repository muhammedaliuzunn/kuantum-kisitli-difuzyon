"""05b_eval_energy.py — enerji/kuvvet aglarinin ATOM BASINA dogru metrikleri.

05'in icindeki ozet, kuvvet hatasini molekul basina topluyordu; burada atom x bilesen
basina MAE/RMSE, denge ve denge disi yapilar ayri ayri raporlanir.
"""
import argparse, json, os, sys
import numpy as np
import torch
from torch.utils.data import DataLoader

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qmudiff.data import load_npz, Stats, QM7XSet                 # noqa: E402
from qmudiff.surrogate import EnergyNet                           # noqa: E402


def evaluate(ckpt, d, idx, st, dev="cpu", bs=32):
    c = torch.load(ckpt, map_location=dev, weights_only=False)
    net = EnergyNet(hid=c["hid"], n_layers=c["layers"])
    net.load_state_dict(c["state"]); net.to(dev).eval()
    es = c["e_std"]
    dl = DataLoader(QM7XSet(d, idx, st, with_forces=True), batch_size=bs)
    eE, eF, nmol, natm = 0.0, 0.0, 0, 0
    sqF = 0.0
    for b in dl:
        h, x, m = b["h"].to(dev), b["x"].to(dev), b["mask"].to(dev)
        e, f = net(h, x, m, forces=True)
        e = e.detach() * es + c["e_mean"]
        f = f.detach() * es
        eE += (e - b["e"].to(dev)).abs().sum().item()
        df = (f - b["F"].to(dev)).abs() * m.unsqueeze(-1)
        eF += df.sum().item()
        sqF += (df ** 2).sum().item()
        nmol += len(e); natm += int(m.sum().item())
    return {"n": nmol, "E_MAE_eV": eE / nmol,
            "E_MAE_eV_per_atom": eE / natm,
            "F_MAE_eV_per_A": eF / (3 * natm),
            "F_RMSE_eV_per_A": float(np.sqrt(sqF / (3 * natm)))}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="data/qm7x_small.npz")
    ap.add_argument("--splits", default="data/splits")
    ap.add_argument("--models", default="models")
    ap.add_argument("--ckpts", nargs="+", default=["energy.pt", "energy_eq.pt"])
    args = ap.parse_args()
    d = load_npz(args.data)
    sp = dict(np.load(os.path.join(args.splits, "splits.npz")))
    st = Stats.load(os.path.join(args.splits, "stats.json"))
    out = {}
    for ck in args.ckpts:
        p = os.path.join(args.models, ck)
        if not os.path.exists(p):
            continue
        out[ck] = {k: evaluate(p, d, sp[k], st)
                   for k in ("val_eq", "val", "test")}
        print(ck, json.dumps(out[ck], indent=2))
    # referans: kuvvetlerin kendi buyuklugu (hatayi olceklemek icin)
    for k in ("val_eq", "val"):
        F = d["F"][sp[k]]; M = d["mask"][sp[k]]
        out.setdefault("reference", {})[k + "_mean_abs_F"] = float(
            (np.abs(F) * M[..., None]).sum() / (3 * M.sum()))
    json.dump(out, open(os.path.join(args.models, "energy_eval.json"), "w"), indent=2)
    print(json.dumps(out.get("reference", {}), indent=2))


if __name__ == "__main__":
    main()
