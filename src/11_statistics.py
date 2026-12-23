"""11_statistics.py — JSR, MAE, kumeli bootstrap, permutasyon testi, Holm (plan bolum 13).

Kumeleme birimi: (hedef uclusu, egitim tohumu). Esli karsilastirmalarda ayni hedef
uclusu esleştirilir. Coklu karsilastirmada Holm duzeltmesi uygulanir.
"""
import argparse, glob, itertools, json, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qmudiff.data import TARGETS                                   # noqa: E402


def clustered_bootstrap(values, clusters, n=2000, seed=0, stat=np.mean):
    """Kume (hedef uclusu) duzeyinde yeniden orneklemeli %95 GA."""
    rng = np.random.default_rng(seed)
    values = np.asarray(values, float); clusters = np.asarray(clusters)
    uc = np.unique(clusters)
    groups = [values[clusters == c] for c in uc]
    out = []
    for _ in range(n):
        pick = rng.integers(0, len(groups), len(groups))
        out.append(stat(np.concatenate([groups[i] for i in pick])))
    lo, hi = np.percentile(out, [2.5, 97.5])
    return float(stat(values)), float(lo), float(hi)


def paired_permutation(a, b, clusters_a, clusters_b, n=5000, seed=0):
    """Hedef uclusu bazinda esli oran farki icin permutasyon testi."""
    rng = np.random.default_rng(seed)
    ca, cb = np.asarray(clusters_a), np.asarray(clusters_b)
    keys = sorted(set(ca.tolist()) & set(cb.tolist()))
    da = np.array([np.mean(np.asarray(a)[ca == k]) for k in keys])
    db = np.array([np.mean(np.asarray(b)[cb == k]) for k in keys])
    d = da - db
    obs = d.mean()
    cnt = 0
    for _ in range(n):
        s = rng.choice([-1, 1], size=len(d))
        if abs((d * s).mean()) >= abs(obs) - 1e-15:
            cnt += 1
    return float(obs), float((cnt + 1) / (n + 1))


def holm(pvals):
    idx = np.argsort(pvals)
    m = len(pvals)
    adj = np.empty(m)
    prev = 0.0
    for r, i in enumerate(idx):
        v = min(1.0, (m - r) * pvals[i])
        prev = max(prev, v)
        adj[i] = prev
    return adj.tolist()


def hypervolume(points, ref):
    """2^k kutu birlesimi yerine basit Monte Carlo (k=3 normalize hata uzayinda)."""
    pts = np.asarray(points, float)
    pts = pts[(pts < ref).all(1)]
    if len(pts) == 0:
        return 0.0
    rng = np.random.default_rng(0)
    s = rng.random((20000, pts.shape[1])) * ref
    dom = (s[:, None, :] >= pts[None, :, :]).all(-1).any(1)
    return float(dom.mean() * np.prod(ref))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chem", default="results/chem")
    ap.add_argument("--dft", default="results/dft")
    ap.add_argument("--out", default="results/stats.json")
    ap.add_argument("--reference", default="qmudiff_seed0",
                    help="karsilastirmalarin referans yontemi")
    ap.add_argument("--targets", default="configs/targets.json")
    args = ap.parse_args()

    # hypervolume icin tolerans birimi: hatalar delta'ya bolunur, boylece
    # eV / e*A / bohr^3 ayni olcege gelir ve referans noktasi 3 delta olur.
    delta = np.array(json.load(open(args.targets))["delta"], float)

    rows = {}
    for f in sorted(glob.glob(os.path.join(args.chem, "*_rows.json"))):
        tag = os.path.basename(f).replace("_rows.json", "")
        rows[tag] = json.load(open(f))

    # ---- yontem adi (tohumlar birlestirilir, kume = (tohum, hedef)) ----
    methods = {}
    for tag, rs in rows.items():
        base = tag.rsplit("_seed", 1)[0]
        seed = tag.rsplit("_seed", 1)[1] if "_seed" in tag else "0"
        for r in rs:
            r["_cluster"] = f"{seed}:{r['target_idx']}"
        methods.setdefault(base, []).extend(rs)

    out = {"per_method": {}, "tests": {}, "notes": [
        "valid = bag dereceleri cozulup RDKit sanitize'dan gecen; "
        "valid_conn = mesafe tabanli baglanti grafigi tek parca ve valanslar makul. "
        "Kalibrasyon: QM7-X denge yapilarinda 1.000/0.997, denge disinda 0.907.",
        "Esli testler JSR_surrogate_conn uzerinden yapilir.",
        "JSR_surrogate bagimsiz degildir (uretimi yonlendiren tahminci).",
        "JSR_DFT bagimsizdir ama PBE0/def2-SVP ile hesaplanmistir; QM7-X "
        "PBE0+MBD/tight ayarlarindan FARKLIDIR (bkz. method_offset.json).",
        "Tum denenen adaylar paydadadir; basarisiz ornekler gizlenmemistir."]}

    for m, rs in methods.items():
        js = [r["joint_surrogate"] for r in rs]
        jsc = [r.get("joint_surrogate_conn", r["joint_surrogate"]) for r in rs]
        vd = [r["valid"] for r in rs]
        vdc = [r.get("valid_conn", r["valid"]) for r in rs]
        cl = [r["_cluster"] for r in rs]
        mean, lo, hi = clustered_bootstrap(js, cl)
        vmean, vlo, vhi = clustered_bootstrap(vd, cl)
        cmean, clo, chi = clustered_bootstrap(jsc, cl)
        vcmean, vclo, vchi = clustered_bootstrap(vdc, cl)
        smi = [r["smiles"] for r in rs if r["valid"]]
        hv = None
        if any(r["valid"] for r in rs):
            # normalize hata (tolerans birimi) -> sabit referans noktasi 3.0
            rowsf = [r for r in rs if r["valid"]]
            dl = np.array([[abs(r[f"pred_{t}"] - r[f"c_{t}"]) for t in TARGETS]
                           for r in rowsf])
            hv = hypervolume(dl / delta, ref=np.array([3.0, 3.0, 3.0]))
        out["per_method"][m] = {
            "n": len(rs),
            "JSR_surrogate_pct": [100 * mean, 100 * lo, 100 * hi],
            "JSR_surrogate_conn_pct": [100 * cmean, 100 * clo, 100 * chi],
            "validity_pct": [100 * vmean, 100 * vlo, 100 * vhi],
            "validity_conn_pct": [100 * vcmean, 100 * vclo, 100 * vchi],
            "uniqueness": len(set(smi)) / max(len(smi), 1),
            "novelty_pct": 100 * float(np.mean([r["novel"] for r in rs])),
            "per_target_in_tol_pct": [100 * float(np.mean([r["in_tol"][k] for r in rs]))
                                      for k in range(3)],
            "hypervolume_surrogate": hv,
            "mean_max_clash_A": float(np.mean([r["max_clash"] for r in rs])),
            "by_region": {reg: 100 * float(np.mean(
                [r["joint_surrogate"] for r in rs if r["region"] == reg]))
                for reg in sorted({r["region"] for r in rs})},
        }

    # ---- esli permutasyon testleri (referansa karsi) + Holm ----
    ref = args.reference.rsplit("_seed", 1)[0]
    if ref in methods:
        names, pv, dd = [], [], []
        for m in methods:
            if m == ref:
                continue
            d, p = paired_permutation(
                [r.get("joint_surrogate_conn", r["joint_surrogate"])
                 for r in methods[ref]],
                [r.get("joint_surrogate_conn", r["joint_surrogate"])
                 for r in methods[m]],
                [r["_cluster"] for r in methods[ref]],
                [r["_cluster"] for r in methods[m]])
            names.append(m); pv.append(p); dd.append(d)
        adj = holm(pv) if pv else []
        out["tests"] = {n: {"delta_JSR_pct": 100 * d, "p": p, "p_holm": a}
                        for n, d, p, a in zip(names, dd, pv, adj)}

    # ---- bagimsiz DFT ----
    dft = {}
    for f in sorted(glob.glob(os.path.join(args.dft, "*_dft.json"))):
        tag = os.path.basename(f).replace("_dft.json", "")
        res = json.load(open(f))
        base = tag.rsplit("_seed", 1)[0]
        ok = [r for r in res if r["converged"] and r["gap_eV"] is not None]
        if not ok:
            continue
        e_g = np.array([abs(r["gap_eV"] - r["c_g"]) for r in ok])
        e_mu = np.array([abs(r["mu_eA"] - r["c_mu"]) for r in ok])
        pol = [r for r in ok if r["alpha_bohr3"] is not None]
        e_a = np.array([abs(r["alpha_bohr3"] - r["c_alpha"]) for r in pol])
        dft[base] = {
            "n_dft": len(res), "n_converged": len(ok),
            "convergence_rate": len(ok) / len(res),
            "MAE_gap_eV": float(e_g.mean()), "RMSE_gap_eV": float(np.sqrt((e_g**2).mean())),
            "MAE_mu_eA": float(e_mu.mean()),
            "MAE_alpha_bohr3": float(e_a.mean()) if len(e_a) else None,
            "n_alpha": len(e_a),
            "surrogate_vs_dft_MAE_gap_eV": float(np.mean(
                [abs(r["pred_g"] - r["gap_eV"]) for r in ok])),
            "surrogate_vs_dft_MAE_mu_eA": float(np.mean(
                [abs(r["pred_mu"] - r["mu_eA"]) for r in ok])),
        }
    out["dft"] = dft

    mo = os.path.join(args.dft, "method_offset.json")
    if os.path.exists(mo):
        ref_rows = [r for r in json.load(open(mo)) if r["converged"]]
        if ref_rows:
            out["method_offset"] = {
                "n": len(ref_rows),
                "gap_bias_eV": float(np.mean([r["gap_eV"] - r["ref_g"] for r in ref_rows])),
                "gap_mae_eV": float(np.mean([abs(r["gap_eV"] - r["ref_g"]) for r in ref_rows])),
                "mu_bias_eA": float(np.mean([r["mu_eA"] - r["ref_mu"] for r in ref_rows])),
                "alpha_bias_bohr3": float(np.mean(
                    [r["alpha_bohr3"] - r["ref_alpha"] for r in ref_rows
                     if r["alpha_bohr3"] is not None] or [np.nan])),
            }
    json.dump(out, open(args.out, "w"), indent=2)
    print(json.dumps(out, indent=2)[:4000])


if __name__ == "__main__":
    main()
