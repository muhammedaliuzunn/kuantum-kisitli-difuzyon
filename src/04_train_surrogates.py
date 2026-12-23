"""04_train_surrogates.py — uc hedef icin tahminciler (plan bolum 5).

Klasik referanslar (Ridge / RandomForest, Coulomb matrisi ozdegerleri + atom sayilari)
ve cok gorevli EGNN deep ensemble. Ayni split'ler, ayni hedef standardizasyonu.
"""
import argparse, json, os, sys, time
import numpy as np
import torch
from torch.utils.data import DataLoader

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qmudiff.data import load_npz, Stats, QM7XSet, TARGETS, ELEMENTS   # noqa: E402
from qmudiff.surrogate import PropertyNet, Ensemble                     # noqa: E402


def coulomb_features(Z, R, M, nmax):
    n = len(Z)
    out = np.zeros((n, nmax + len(ELEMENTS) + 3), np.float32)
    for i in range(n):
        k = int(M[i].sum())
        z = Z[i][:k].astype(np.float64)
        r = R[i][:k].astype(np.float64)
        d = np.linalg.norm(r[:, None] - r[None, :], axis=-1)
        with np.errstate(divide="ignore", invalid="ignore"):
            C = np.where(d > 0, np.outer(z, z) / np.where(d > 0, d, 1), 0.0)
        np.fill_diagonal(C, 0.5 * z ** 2.4)
        ev = np.sort(np.abs(np.linalg.eigvalsh(C)))[::-1]
        out[i, :len(ev)] = ev
        for j, e in enumerate(ELEMENTS):
            out[i, nmax + j] = (Z[i][:k] == e).sum()
        iu = np.triu_indices(k, 1)
        out[i, nmax + len(ELEMENTS):] = [d[iu].mean(), d[iu].max(), k]
    return out


def evaluate(pred, true):
    e = pred - true
    ss = ((true - true.mean(0)) ** 2).sum(0)
    return {"MAE": np.abs(e).mean(0).tolist(),
            "RMSE": np.sqrt((e ** 2).mean(0)).tolist(),
            "R2": (1 - (e ** 2).sum(0) / np.maximum(ss, 1e-12)).tolist()}


def run_classical(d, sp, stats, nmax, out):
    from sklearn.linear_model import Ridge
    from sklearn.ensemble import RandomForestRegressor
    res = {}
    idx = {k: sp[k] for k in ("train", "val", "test", "ood")}
    # hiz icin egitimi altornekle
    rng = np.random.default_rng(0)
    if len(idx["train"]) > 20000:
        idx["train"] = rng.choice(idx["train"], 20000, replace=False)
    X = {k: coulomb_features(d["Z"][v], d["R"][v], d["mask"][v], nmax)
         for k, v in idx.items()}
    Y = {k: np.stack([d[t][v] for t in TARGETS], 1) for k, v in idx.items()}
    for name, mdl in [("ridge", Ridge(alpha=1.0)),
                      ("rf", RandomForestRegressor(n_estimators=120, n_jobs=-1,
                                                   random_state=0, min_samples_leaf=2))]:
        t0 = time.time()
        mdl.fit(X["train"], Y["train"])
        res[name] = {k: evaluate(mdl.predict(X[k]), Y[k]) for k in ("test", "ood")}
        res[name]["fit_s"] = round(time.time() - t0, 1)
        print(name, json.dumps(res[name]["test"]))
    return res


def train_egnn(d, sp, stats, args, seed, dev):
    torch.manual_seed(seed)
    tr = QM7XSet(d, sp["train"], stats)
    va = QM7XSet(d, sp["val"], stats)
    dl = DataLoader(tr, batch_size=args.batch, shuffle=True, drop_last=True)
    vl = DataLoader(va, batch_size=256)
    net = PropertyNet(hid=args.hid, n_layers=args.layers).to(dev)
    opt = torch.optim.AdamW(net.parameters(), lr=args.lr, weight_decay=1e-12)
    sch = torch.optim.lr_scheduler.OneCycleLR(opt, args.lr, total_steps=args.steps,
                                              pct_start=0.1)
    hub = torch.nn.HuberLoss(delta=1.0)
    step, t0 = 0, time.time()
    while step < args.steps:
        for b in dl:
            y = stats.norm_y(b["y"].to(dev))
            p, _ = net(b["h"].to(dev), b["x"].to(dev), b["mask"].to(dev))
            loss = hub(p, y)
            opt.zero_grad(); loss.backward()
            torch.nn.utils.clip_grad_norm_(net.parameters(), 10.0)
            opt.step(); sch.step(); step += 1
            if step % 200 == 0:
                print(f"  seed{seed} step {step}/{args.steps} loss {loss.item():.4f} "
                      f"{time.time()-t0:.0f}s", flush=True)
            if step >= args.steps:
                break
    net.eval()
    with torch.no_grad():
        P, Y = [], []
        for b in vl:
            p, _ = net(b["h"].to(dev), b["x"].to(dev), b["mask"].to(dev))
            P.append(stats.denorm_y(p).cpu().numpy()); Y.append(b["y"].numpy())
    print(f"  seed{seed} val:", evaluate(np.concatenate(P), np.concatenate(Y))["MAE"])
    return net


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="data/qm7x_small.npz")
    ap.add_argument("--splits", default="data/splits")
    ap.add_argument("--out", default="models")
    ap.add_argument("--hid", type=int, default=128)
    ap.add_argument("--layers", type=int, default=4)
    ap.add_argument("--batch", type=int, default=64)
    ap.add_argument("--lr", type=float, default=1e-3)
    ap.add_argument("--steps", type=int, default=4000)
    ap.add_argument("--ensemble", type=int, default=3)
    ap.add_argument("--skip-classical", action="store_true")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    dev = "cuda" if torch.cuda.is_available() else "cpu"

    d = load_npz(args.data)
    sp = dict(np.load(os.path.join(args.splits, "splits.npz")))
    stats = Stats.load(os.path.join(args.splits, "stats.json"))
    nmax = d["Z"].shape[1]

    res = {}
    if not args.skip_classical:
        res["classical"] = run_classical(d, sp, stats, nmax, args.out)

    members = []
    for s in range(args.ensemble):
        print(f"[EGNN] ensemble uyesi {s+1}/{args.ensemble}", flush=True)
        members.append(train_egnn(d, sp, stats, args, s, dev))
    ens = Ensemble(members).to(dev).eval()
    torch.save({"state": ens.state_dict(), "hid": args.hid, "layers": args.layers,
                "k": args.ensemble}, os.path.join(args.out, "surrogate_ens.pt"))

    # --- test / OOD degerlendirmesi + belirsizlik kalibrasyonu ---
    res["egnn_ensemble"] = {}
    for split in ("test", "ood", "val"):
        ds = QM7XSet(d, sp[split], stats)
        dl = DataLoader(ds, batch_size=256)
        P, S, Y = [], [], []
        with torch.no_grad():
            for b in dl:
                p, s = ens(b["h"].to(dev), b["x"].to(dev), b["mask"].to(dev))
                P.append(stats.denorm_y(p).cpu().numpy())
                S.append((s * torch.tensor(stats.y_std)).cpu().numpy())
                Y.append(b["y"].numpy())
        P, S, Y = map(np.concatenate, (P, S, Y))
        m = evaluate(P, Y)
        err = np.abs(P - Y)
        m["unc_err_corr"] = [float(np.corrcoef(S[:, k], err[:, k])[0, 1])
                             for k in range(3)]
        m["cov90"] = [float((err[:, k] <= 1.645 * S[:, k]).mean()) for k in range(3)]
        res["egnn_ensemble"][split] = m
        np.savez(os.path.join(args.out, f"surrogate_pred_{split}.npz"), P=P, S=S, Y=Y)
        print(split, json.dumps(m))
    json.dump(res, open(os.path.join(args.out, "surrogate_metrics.json"), "w"), indent=2)


if __name__ == "__main__":
    main()
