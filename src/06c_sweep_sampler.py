"""06c_sweep_sampler.py — CFG agirligi ve ornekleme adimi secimi (DOGRULAMA hedefleriyle).

Plan bolum 8: "Degerler pilot ve dogrulama setiyle secilir." Test hedefleri
bu secimde KULLANILMAZ.
"""
import argparse, itertools, json, os, sys, time
import numpy as np
import torch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qmudiff.data import (load_npz, Stats, TARGETS, ELEMENTS,       # noqa: E402
                          sample_n_atoms)
from qmudiff.diffusion import Diffusion                              # noqa: E402
from qmudiff.chem import validate                                    # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", default="models/edm_cond_all.pt")
    ap.add_argument("--data", default="data/qm7x_small.npz")
    ap.add_argument("--splits", default="data/splits")
    ap.add_argument("--n", type=int, default=24)
    ap.add_argument("--w", nargs="+", type=float, default=[0.0, 1.0, 2.0, 3.0])
    ap.add_argument("--steps", nargs="+", type=int, default=[100, 250])
    ap.add_argument("--out", default="models/sampler_sweep.json")
    args = ap.parse_args()
    dev = "cpu"

    d = load_npz(args.data)
    sp = dict(np.load(os.path.join(args.splits, "splits.npz")))
    st = Stats.load(os.path.join(args.splits, "stats.json"))
    c = torch.load(args.ckpt, map_location=dev, weights_only=False)
    m = Diffusion(hid=c["hid"], n_layers=c["layers"], T=c["T"],
                  x_scale=c.get("x_scale", 1.0), h_scale=c.get("h_scale", 0.25))
    m.load_state_dict(c.get("ema") or c["state"]); m.eval()

    rng = np.random.default_rng(0)
    yv = np.stack([d[t][sp["val_eq"]] for t in TARGETS], 1)
    sel = rng.choice(len(yv), args.n, replace=True)
    cc = torch.tensor(yv[sel], dtype=torch.float32)
    cn = st.norm_y(cc)

    res = []
    for w, steps in itertools.product(args.w, args.steps):
        torch.manual_seed(0)
        r2 = np.random.default_rng(0)
        na = np.clip(sample_n_atoms(st, args.n, r2), 4, None)
        t0 = time.time()
        x, h, mask, _ = m.sample(na, cn, w=w, steps=steps, device=dev)
        Z = np.array(ELEMENTS, np.int16)[h.argmax(-1).numpy()] * mask.numpy().astype(int)
        R = x.detach().numpy()
        vs = [validate(Z[i][:int(na[i])], R[i][:int(na[i])]) for i in range(args.n)]
        row = {"w": w, "steps": steps,
               "valid_conn": float(np.mean([v["valid_conn"] for v in vs])),
               "valid_smiles": float(np.mean([v["valid"] for v in vs])),
               "seconds": round(time.time() - t0, 1)}
        res.append(row); print(json.dumps(row), flush=True)
    best = max(res, key=lambda r: (r["valid_conn"], r["valid_smiles"]))
    json.dump({"sweep": res, "best": best}, open(args.out, "w"), indent=2)
    print("secilen:", json.dumps(best))


if __name__ == "__main__":
    main()
