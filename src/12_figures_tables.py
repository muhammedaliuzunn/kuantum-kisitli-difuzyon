"""12_figures_tables.py — makale figurleri ve tablolari (plan bolum 16).

Sadece gercek sonuclardan uretir; eksik olan figur ciktisi atlanir (uydurma deger yok).
"""
import argparse, glob, json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                   # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qmudiff.data import load_npz, TARGETS                        # noqa: E402

LBL = [r"HOMO-LUMO araligi $g$ (eV)", r"dipol $\mu$ (e$\cdot$Å)",
       r"polarize edilebilirlik $\alpha$ (bohr$^3$)"]


def fig2_joint(data, sp, cfg, out):
    y = {k: np.stack([data[t][sp[k]] for t in TARGETS], 1)
         for k in ("train_eq", "val_eq", "test_eq", "ood_eq")}
    tg = np.array(cfg["targets"])
    fig, ax = plt.subplots(1, 3, figsize=(13, 4))
    pairs = [(0, 1), (0, 2), (1, 2)]
    for a, (i, j) in zip(ax, pairs):
        a.scatter(y["train_eq"][:, i], y["train_eq"][:, j], s=4, alpha=.25,
                  label="egitim", c="#888")
        a.scatter(y["ood_eq"][:, i], y["ood_eq"][:, j], s=6, alpha=.5,
                  label="OOD", c="#d62728")
        a.scatter(tg[:, i], tg[:, j], s=55, marker="*", c="#1f77b4", label="hedefler")
        a.set_xlabel(LBL[i]); a.set_ylabel(LBL[j])
    ax[0].legend(fontsize=8)
    fig.suptitle("Sekil 2 — hedeflerin ortak dagilimi, split ve secilen hedefler")
    fig.tight_layout(); fig.savefig(out, dpi=150); plt.close(fig)


def fig3_calibration(models, out):
    f = os.path.join(models, "surrogate_pred_test.npz")
    if not os.path.exists(f):
        return
    d = np.load(f)
    P, S, Y = d["P"], d["S"], d["Y"]
    fig, ax = plt.subplots(2, 3, figsize=(13, 7))
    for k in range(3):
        ax[0, k].scatter(Y[:, k], P[:, k], s=4, alpha=.3)
        lim = [min(Y[:, k].min(), P[:, k].min()), max(Y[:, k].max(), P[:, k].max())]
        ax[0, k].plot(lim, lim, "k--", lw=1)
        ax[0, k].set_xlabel("QM7-X " + LBL[k]); ax[0, k].set_ylabel("tahmin")
        err = np.abs(P[:, k] - Y[:, k])
        q = np.argsort(S[:, k])
        b = np.array_split(q, 10)
        ax[1, k].plot([S[i, k].mean() for i in b], [err[i].mean() for i in b], "o-")
        ax[1, k].set_xlabel(r"ensemble $\sigma$"); ax[1, k].set_ylabel("ortalama |hata|")
    fig.suptitle("Sekil 3 — tahminci dogrulugu ve belirsizlik kalibrasyonu (test)")
    fig.tight_layout(); fig.savefig(out, dpi=150); plt.close(fig)


def fig4_dft(dft_dir, out):
    files = sorted(glob.glob(os.path.join(dft_dir, "*_dft.json")))
    files = [f for f in files if "method_offset" not in f]
    if not files:
        return
    fig, ax = plt.subplots(1, 3, figsize=(13, 4))
    keys = [("gap_eV", "c_g"), ("mu_eA", "c_mu"), ("alpha_bohr3", "c_alpha")]
    for f in files:
        rs = [r for r in json.load(open(f)) if r["converged"]]
        tag = os.path.basename(f).replace("_dft.json", "")
        for a, (dk, ck) in zip(ax, keys):
            xs = [r[ck] for r in rs if r.get(dk) is not None]
            ys = [r[dk] for r in rs if r.get(dk) is not None]
            if xs:
                a.scatter(xs, ys, s=22, alpha=.75, label=tag)
    for a, l in zip(ax, LBL):
        lim = a.get_xlim()
        a.plot(lim, lim, "k--", lw=1)
        a.set_xlabel("hedef " + l); a.set_ylabel("bagimsiz DFT (PBE0/def2-SVP)")
    ax[0].legend(fontsize=7)
    fig.suptitle("Sekil 4 — bagimsiz DFT ile hedef karsilastirmasi (yontem farki raporlanir)")
    fig.tight_layout(); fig.savefig(out, dpi=150); plt.close(fig)


def fig6_ablation(stats, out):
    pm = stats["per_method"]
    names = list(pm)
    v = [pm[n]["JSR_surrogate_pct"][0] for n in names]
    lo = [pm[n]["JSR_surrogate_pct"][0] - pm[n]["JSR_surrogate_pct"][1] for n in names]
    hi = [pm[n]["JSR_surrogate_pct"][2] - pm[n]["JSR_surrogate_pct"][0] for n in names]
    val = [pm[n]["validity_pct"][0] for n in names]
    o = np.argsort(v)[::-1]
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.5))
    ax[0].bar(range(len(o)), [v[i] for i in o],
              yerr=[[lo[i] for i in o], [hi[i] for i in o]], capsize=3, color="#1f77b4")
    ax[0].set_xticks(range(len(o))); ax[0].set_xticklabels([names[i] for i in o],
                                                          rotation=35, ha="right", fontsize=8)
    ax[0].set_ylabel("JSR (vekil, %)  [%95 kumeli bootstrap]")
    ax[1].bar(range(len(o)), [val[i] for i in o], color="#2ca02c")
    ax[1].set_xticks(range(len(o))); ax[1].set_xticklabels([names[i] for i in o],
                                                          rotation=35, ha="right", fontsize=8)
    ax[1].set_ylabel("kimyasal gecerlilik (%)")
    fig.suptitle("Sekil 6 — benchmark ve ablasyon")
    fig.tight_layout(); fig.savefig(out, dpi=150); plt.close(fig)


def fig5_pareto(chem_dir, out):
    fs = sorted(glob.glob(os.path.join(chem_dir, "*_rows.json")))
    if not fs:
        return
    fig, ax = plt.subplots(figsize=(6, 5))
    for f in fs:
        rs = [r for r in json.load(open(f)) if r["valid"]]
        if not rs:
            continue
        cfg = json.load(open("configs/targets.json"))
        dl = np.array(cfg["delta"])
        e = np.array([[abs(r[f"pred_{t}"] - r[f"c_{t}"]) for t in TARGETS] for r in rs]) / dl
        ax.scatter(e[:, 0], e[:, 1], s=14, alpha=.6,
                   label=os.path.basename(f).replace("_rows.json", ""))
    ax.axhline(1, ls="--", c="k", lw=1); ax.axvline(1, ls="--", c="k", lw=1)
    ax.set_xlabel(r"$|g-g^*|/\delta_g$"); ax.set_ylabel(r"$|\mu-\mu^*|/\delta_\mu$")
    ax.set_xlim(0, 4); ax.set_ylim(0, 4); ax.legend(fontsize=7)
    ax.set_title("Sekil 5 — tolerans-normalize hata uzayi (vekil)")
    fig.tight_layout(); fig.savefig(out, dpi=150); plt.close(fig)


def tables(stats, split_rep, surr, out_dir):
    md = ["# Tablolar\n", "## Tablo 1 — veri bolumu\n",
          "| bolum | yapi | denge yapisi |", "|---|---|---|"]
    for k in ("train", "val", "test", "ood"):
        md.append(f"| {k} | {split_rep[k]} | {split_rep[k+'_eq']} |")
    md += ["\n## Tablo 2 — tahminci benchmarki (test, fiziksel birim)\n",
           "| model | MAE g (eV) | MAE mu (e·Å) | MAE alpha (bohr³) |", "|---|---|---|---|"]
    if "classical" in surr:
        for k, v in surr["classical"].items():
            if isinstance(v, dict) and "test" in v:
                m = v["test"]["MAE"]
                md.append(f"| {k} | {m[0]:.3f} | {m[1]:.3f} | {m[2]:.2f} |")
    for sp in ("test", "ood"):
        m = surr["egnn_ensemble"][sp]["MAE"]
        md.append(f"| EGNN ensemble ({sp}) | {m[0]:.3f} | {m[1]:.3f} | {m[2]:.2f} |")
    md += ["\n## Tablo 3 — uretim benchmarki\n",
           "| yontem | n | JSR_vekil % [%95 GA] | gecerlilik % | benzersizlik | "
           "yenilik % | uretim s |", "|---|---|---|---|---|---|---|"]
    for n, v in sorted(stats["per_method"].items(),
                       key=lambda kv: -kv[1]["JSR_surrogate_pct"][0]):
        j = v["JSR_surrogate_pct"]
        md.append(f"| {n} | {v['n']} | {j[0]:.1f} [{j[1]:.1f}, {j[2]:.1f}] | "
                  f"{v['validity_pct'][0]:.1f} | {v['uniqueness']:.2f} | "
                  f"{v['novelty_pct']:.1f} | - |")
    if stats.get("dft"):
        md += ["\n## Tablo 4 — bagimsiz DFT (PBE0/def2-SVP; QM7-X ayarlarindan farkli)\n",
               "| yontem | DFT adedi | yakinsama | MAE g (eV) | MAE mu (e·Å) | "
               "MAE alpha (bohr³) |", "|---|---|---|---|---|---|"]
        for n, v in stats["dft"].items():
            md.append(f"| {n} | {v['n_dft']} | {v['convergence_rate']:.2f} | "
                      f"{v['MAE_gap_eV']:.3f} | {v['MAE_mu_eA']:.3f} | "
                      f"{(v['MAE_alpha_bohr3'] if v['MAE_alpha_bohr3'] is not None else float('nan')):.2f} |")
    if stats.get("tests"):
        md += ["\n## Tablo 5 — esli permutasyon testleri (Q-MuDiff'e karsi, Holm)\n",
               "| karsilastirma | ΔJSR (puan) | p | p_Holm |", "|---|---|---|---|"]
        for n, v in stats["tests"].items():
            md.append(f"| qmudiff - {n} | {v['delta_JSR_pct']:+.1f} | {v['p']:.4f} | "
                      f"{v['p_holm']:.4f} |")
    open(os.path.join(out_dir, "tables.md"), "w", encoding="utf-8").write("\n".join(md))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="data/qm7x_small.npz")
    ap.add_argument("--splits", default="data/splits")
    ap.add_argument("--models", default="models")
    ap.add_argument("--chem", default="results/chem")
    ap.add_argument("--dft", default="results/dft")
    ap.add_argument("--stats", default="results/stats.json")
    ap.add_argument("--out", default="results/figures")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    d = load_npz(args.data)
    sp = dict(np.load(os.path.join(args.splits, "splits.npz")))
    cfg = json.load(open("configs/targets.json"))
    fig2_joint(d, sp, cfg, os.path.join(args.out, "fig2_joint_distribution.png"))
    fig3_calibration(args.models, os.path.join(args.out, "fig3_calibration.png"))
    fig4_dft(args.dft, os.path.join(args.out, "fig4_dft.png"))
    fig5_pareto(args.chem, os.path.join(args.out, "fig5_pareto.png"))
    if os.path.exists(args.stats):
        stats = json.load(open(args.stats))
        fig6_ablation(stats, os.path.join(args.out, "fig6_ablation.png"))
        tables(stats, json.load(open(os.path.join(args.splits, "split_report.json"))),
               json.load(open(os.path.join(args.models, "surrogate_metrics.json"))),
               args.out)
    print("figurler:", os.listdir(args.out))


if __name__ == "__main__":
    main()
