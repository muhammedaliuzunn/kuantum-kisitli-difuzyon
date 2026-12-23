"""09_validate_chemistry.py — RDKit kimyasal denetim + geometri + vekil JSR (plan bolum 10, 13).

DIKKAT: burada hesaplanan JSR_surrogate, uretimi yonlendiren tahminciyle olculur ve
BAGIMSIZ DEGILDIR. Bagimsiz olcum 10_run_dft.py (PySCF) ile yapilir.
"""
import argparse, glob, json, os, sys
import numpy as np
import torch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qmudiff.data import (load_npz, Stats, TARGETS, ELEMENTS, Z2IDX,   # noqa: E402
                          z_to_onehot)
from qmudiff.chem import validate, geometry_report                      # noqa: E402
from qmudiff.surrogate import PropertyNet, Ensemble                     # noqa: E402


def surrogate_predict(ens, stats, Z, R, dev, bs=64):
    P, S = [], []
    for i in range(0, len(Z), bs):
        z, r = Z[i:i + bs], R[i:i + bs]
        m = torch.tensor((z > 0).astype(np.float32), device=dev)
        h = torch.tensor(z_to_onehot(z), device=dev)
        x = torch.tensor(r, device=dev)
        with torch.no_grad():
            p, s = ens(h, x, m)
        P.append(stats.denorm_y(p).cpu().numpy())
        S.append((s * torch.tensor(stats.y_std)).cpu().numpy())
    return np.concatenate(P), np.concatenate(S)


def fp_diversity(smiles):
    """Morgan fingerprint ikili Tanimoto uzakliginin ortalamasi (plan bolum 13).

    1 - ortalama benzerlik. 2'den az benzersiz molekul varsa tanimsizdir ve
    None doner; tahmin edilmis bir deger uretilmez.
    """
    from rdkit import Chem, DataStructs
    from rdkit.Chem import rdFingerprintGenerator

    uniq = sorted(set(s for s in smiles if s))
    if len(uniq) < 2:
        return None
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    fps = []
    for smi in uniq:
        m = Chem.MolFromSmiles(smi)
        if m is not None:
            fps.append(gen.GetFingerprint(m))
    if len(fps) < 2:
        return None
    sims = []
    for i in range(len(fps)):
        sims.extend(DataStructs.BulkTanimotoSimilarity(fps[i], fps[i + 1:]))
    return float(1.0 - np.mean(sims)) if sims else None



def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", nargs="+", required=True)
    ap.add_argument("--data", default="data/qm7x_small.npz")
    ap.add_argument("--splits", default="data/splits")
    ap.add_argument("--models", default="models")
    ap.add_argument("--out", default="results/chem")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    dev = "cpu"

    d = load_npz(args.data)
    sp = dict(np.load(os.path.join(args.splits, "splits.npz")))
    st = Stats.load(os.path.join(args.splits, "stats.json"))
    dmin = np.load(os.path.join(args.splits, "dmin.npy"))

    s = torch.load(os.path.join(args.models, "surrogate_ens.pt"), map_location=dev,
                   weights_only=False)
    ens = Ensemble([PropertyNet(hid=s["hid"], n_layers=s["layers"])
                    for _ in range(s["k"])])
    ens.load_state_dict(s["state"]); ens.eval()

    # egitim bag grafikleri (yenilik icin)
    train_smiles = set()
    for j in sp["train_eq"]:
        k = int(d["mask"][j].sum())
        v = validate(d["Z"][j][:k], d["R"][j][:k])
        if v["valid"]:
            train_smiles.add(v["smiles"])
    print(f"egitim kanonik SMILES: {len(train_smiles)}")

    files = [f for pat in args.results for f in sorted(glob.glob(pat))]
    summary = {}
    for f in files:
        r = np.load(f, allow_pickle=True)
        Z, R, C, delta = r["Z"], r["R"], r["c"], r["delta"]
        P, S = surrogate_predict(ens, st, Z, R, dev)
        rows = []
        for i in range(len(Z)):
            k = int((Z[i] > 0).sum())
            z, x = Z[i][:k], R[i][:k]
            v = validate(z, x)
            g = geometry_report(z, x, dmin, Z2IDX)
            within = np.abs(P[i] - C[i]) <= delta
            rows.append({
                "idx": i, "n_atoms": k, "valid": v["valid"],
                "valid_conn": v["valid_conn"], "reason": v["reason"],
                "smiles": v["smiles"], "region": str(r["region"][i]),
                "target_idx": int(r["target_idx"][i]),
                **{f"pred_{t}": float(P[i][j]) for j, t in enumerate(TARGETS)},
                **{f"sig_{t}": float(S[i][j]) for j, t in enumerate(TARGETS)},
                **{f"c_{t}": float(C[i][j]) for j, t in enumerate(TARGETS)},
                "in_tol": [bool(b) for b in within],
                "joint_surrogate": bool(v["valid"] and within.all()),
                "joint_surrogate_conn": bool(v["valid_conn"] and within.all()),
                **g,
                "novel": bool(v["valid"] and v["smiles"] not in train_smiles)})
        valid = np.array([x["valid"] for x in rows])
        smi = [x["smiles"] for x in rows if x["valid"]]
        js = np.array([x["joint_surrogate"] for x in rows])
        jsc = np.array([x["joint_surrogate_conn"] for x in rows])
        tag = os.path.basename(f).replace(".npz", "")
        summary[tag] = {
            "n": len(rows),
            "validity": float(valid.mean()),
            "validity_conn": float(np.mean([x["valid_conn"] for x in rows])),
            "JSR_surrogate_conn": float(jsc.mean() * 100),
            "uniqueness": float(len(set(smi)) / max(len(smi), 1)),
            "novelty": float(np.mean([x["novel"] for x in rows])),
            "fp_diversity": fp_diversity(smi),
            "JSR_surrogate": float(js.mean() * 100),
            "per_target_in_tol": [float(np.mean([x["in_tol"][k] for x in rows]))
                                  for k in range(3)],
            "mean_max_clash": float(np.mean([x["max_clash"] for x in rows])),
            "gen_seconds": float(r["gen_seconds"]),
            "reasons": {k: int(v) for k, v in
                        zip(*np.unique([x["reason"] for x in rows],
                                       return_counts=True))}}
        json.dump(rows, open(os.path.join(args.out, f"{tag}_rows.json"), "w"))
        print(tag, json.dumps(summary[tag]))
    json.dump(summary, open(os.path.join(args.out, "chem_summary.json"), "w"), indent=2)


if __name__ == "__main__":
    main()
