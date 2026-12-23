"""08_generate_baselines.py — B0 (en yakin komsu) ve B1' (konformer tabanli) referanslar.

B0: egitim kumesinden hedefe en yakin molekulu getirir. Uretim degildir; erisim tabanidir
    (hedefi saglayan bir molekul VARSA bulunur -> ust sinir gostergesi).
B1': egitimden rastgele bir molekul grafigi secilip farkli bir konformeri verilir
    (GraphVAE+ETKDG'nin ucuz vekili; tam GraphVAE bu pilotta egitilmemistir).
B2/B3/B4/Q-MuDiff icin 07_qmudiff.py kullanilir.
"""
import argparse, json, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qmudiff.data import load_npz, TARGETS                    # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="data/qm7x_small.npz")
    ap.add_argument("--splits", default="data/splits")
    ap.add_argument("--targets", default="configs/targets.json")
    ap.add_argument("--out", default="results")
    ap.add_argument("--mode", default="b0_nn", choices=["b0_nn", "b1_conformer"])
    ap.add_argument("--n-per-target", type=int, default=20)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    rng = np.random.default_rng(args.seed)

    d = load_npz(args.data)
    sp = dict(np.load(os.path.join(args.splits, "splits.npz")))
    cfg = json.load(open(args.targets))
    tg = np.array(cfg["targets"], np.float32)
    labels = np.array(cfg["labels"]); delta = np.array(cfg["delta"], np.float32)

    pool = sp["train_eq"]
    Y = np.stack([d[t][pool] for t in TARGETS], 1)
    t0 = time.time()
    Zs, Rs, Cs, Ls, Ns, Ts = [], [], [], [], [], []
    for ti, c in enumerate(tg):
        if args.mode == "b0_nn":
            dist = np.abs((Y - c) / delta).max(1)             # tolerans-normalize
            order = np.argsort(dist)[:args.n_per_target]
        else:
            order = rng.choice(len(pool), args.n_per_target, replace=False)
        for o in order:
            j = pool[o]
            k = int(d["mask"][j].sum())
            Zs.append(d["Z"][j][:k]); Rs.append(d["R"][j][:k])
            Cs.append(c); Ls.append(labels[ti]); Ns.append(k); Ts.append(ti)

    nmax = max(len(z) for z in Zs)
    Z = np.zeros((len(Zs), nmax), np.int16)
    R = np.zeros((len(Zs), nmax, 3), np.float32)
    for i, (z, r) in enumerate(zip(Zs, Rs)):
        Z[i, :len(z)] = z; R[i, :len(z)] = r
    out = os.path.join(args.out, f"{args.mode}_seed{args.seed}.npz")
    np.savez_compressed(out, Z=Z, R=R, c=np.array(Cs), region=np.array(Ls),
                        n_atoms=np.array(Ns), target_idx=np.array(Ts), delta=delta,
                        mode=args.mode, seed=args.seed, gen_seconds=time.time() - t0)
    print(f"{out}: {len(Z)} aday")


if __name__ == "__main__":
    main()
