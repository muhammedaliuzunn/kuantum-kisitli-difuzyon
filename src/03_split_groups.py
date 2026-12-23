"""03_split_groups.py — molekul bazli sizintisiz bolme, OOD alt kumesi, normalizasyon.

Plan bolum 4: grup duzeyinde %80/%10/%10; test icin ayrica OOD (egitimde gorulmeyen
bilesim ailesi) alt kumesi. Normalizasyon istatistikleri YALNIZCA egitimden.
"""
import argparse, json, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qmudiff.data import load_npz, Stats                      # noqa: E402
from qmudiff.guidance import pair_min_distances               # noqa: E402


def composition_key(Z, mask):
    z = Z[mask > 0]
    return tuple(sorted((int(e), int((z == e).sum())) for e in np.unique(z) if e > 1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="data/qm7x_small.npz")
    ap.add_argument("--out", default="data/splits")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--ood-frac", type=float, default=0.10,
                    help="OOD icin ayrilacak bilesim ailesi orani")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    rng = np.random.default_rng(args.seed)

    d = load_npz(args.data)
    mol = d["mol_id"]
    mols = np.unique(mol)

    # --- OOD: bilesim ailelerinin bir kismi tamamen disarida birakilir ---
    comps = {}
    for m in mols:
        i = np.flatnonzero(mol == m)[0]
        comps.setdefault(composition_key(d["Z"][i], d["mask"][i]), []).append(m)
    ckeys = sorted(comps.keys())
    rng.shuffle(ckeys)
    n_ood = max(1, int(len(ckeys) * args.ood_frac))
    ood_mols = np.array([m for k in ckeys[:n_ood] for m in comps[k]])
    rest = np.array([m for m in mols if m not in set(ood_mols.tolist())])

    rng.shuffle(rest)
    n = len(rest)
    n_tr, n_va = int(0.8 * n), int(0.1 * n)
    tr_m, va_m, te_m = rest[:n_tr], rest[n_tr:n_tr + n_va], rest[n_tr + n_va:]

    sel = lambda ms: np.flatnonzero(np.isin(mol, ms))          # noqa: E731
    splits = {"train": sel(tr_m), "val": sel(va_m), "test": sel(te_m),
              "ood": sel(ood_mols)}
    # denge / denge disi alt kumeler
    eq = d["is_eq"] == 1
    for k in list(splits):
        splits[k + "_eq"] = splits[k][eq[splits[k]]]

    stats = Stats.fit(d, splits["train"])
    stats.save(os.path.join(args.out, "stats.json"))
    dmin = pair_min_distances(d, splits["val"][:2000])
    np.save(os.path.join(args.out, "dmin.npy"), dmin)

    np.savez(os.path.join(args.out, "splits.npz"), **splits,
             train_mols=tr_m, val_mols=va_m, test_mols=te_m, ood_mols=ood_mols)
    rep = {k: int(len(v)) for k, v in splits.items()}
    rep.update(n_molecules=int(len(mols)), n_comp_families=len(ckeys),
               ood_families=n_ood,
               leakage=int(len(set(tr_m) & set(te_m)) + len(set(tr_m) & set(ood_mols))))
    json.dump(rep, open(os.path.join(args.out, "split_report.json"), "w"), indent=2)
    print(json.dumps(rep, indent=2))
    print("dmin (A) ornegi C-C/C-H:", dmin[1, 1], dmin[1, 0])


if __name__ == "__main__":
    main()
