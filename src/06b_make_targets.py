"""06b_make_targets.py — hedef ucluleri ve TOLERANSLARI sabitler (plan bolum 9, 12).

Toleranslar uretimden ONCE, tahminci test MAE'sinden tureterek sabitlenir:
    delta_k = factor * MAE_k(test)
Hedefler yalnizca gercek (fiziksel olarak mumkun) egitim molekullerinden alinir.
Ayrica OOD hedefler kesif amaciyla ayri dosyaya yazilir.
"""
import argparse, json, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qmudiff.data import load_npz, TARGETS                        # noqa: E402
from qmudiff.targets import build_targets, deltas_from_mae        # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="data/qm7x_small.npz")
    ap.add_argument("--splits", default="data/splits")
    ap.add_argument("--metrics", default="models/surrogate_metrics.json")
    ap.add_argument("--n", type=int, default=18)
    ap.add_argument("--factor", type=float, default=1.5)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default="configs/targets.json")
    args = ap.parse_args()
    os.makedirs(os.path.dirname(args.out), exist_ok=True)

    d = load_npz(args.data)
    sp = dict(np.load(os.path.join(args.splits, "splits.npz")))
    mae = json.load(open(args.metrics))["egnn_ensemble"]["test"]["MAE"]
    delta = deltas_from_mae(mae, args.factor)

    ytr = np.stack([d[t][sp["train_eq"]] for t in TARGETS], 1)
    tg, lab = build_targets(ytr, n=args.n, seed=args.seed)
    cfg = {"targets": tg.tolist(), "labels": lab.tolist(),
           "delta": delta.tolist(), "delta_rule": f"{args.factor} x test MAE",
           "surrogate_test_MAE": mae, "names": list(TARGETS),
           "units": ["eV", "e*A", "bohr^3"], "source": "train_eq"}
    json.dump(cfg, open(args.out, "w"), indent=2)

    yood = np.stack([d[t][sp["ood_eq"]] for t in TARGETS], 1)
    if len(yood) >= 9:
        tgo, labo = build_targets(yood, n=9, seed=args.seed)
        json.dump({**cfg, "targets": tgo.tolist(), "labels": labo.tolist(),
                   "source": "ood_eq"},
                  open(args.out.replace(".json", "_ood.json"), "w"), indent=2)
    print(json.dumps({"delta": delta.tolist(), "n_targets": len(tg),
                      "regions": dict(zip(*np.unique(lab, return_counts=True)))},
                     indent=2, default=str))


if __name__ == "__main__":
    main()
