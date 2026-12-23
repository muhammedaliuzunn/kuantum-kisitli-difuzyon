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
    """Hedef ile bagimsiz DFT karsilastirmasi.

    ONEMLI: PySCF PBE0/def2-SVP ile QM7-X PBE0+MBD/tight ayni degildir. Olculen
    sistematik kayma method_offset.json'dan okunur ve DFT degerlerinden cikarilir,
    boylece y=x kosegeni gecerli bir referans olur. Kayma uygulanmazsa taban
    yontemler olduklarindan kotu gorunur. gap icin kayma TUTARSIZ oldugundan o
    panelde ayrica uyari yazilir.
    """
    files = sorted(glob.glob(os.path.join(dft_dir, "*_dft.json")))
    files = [f for f in files if "method_offset" not in f]
    if not files:
        return
    keys = [("gap_eV", "c_g"), ("mu_eA", "c_mu"), ("alpha_bohr3", "c_alpha")]

    # --- olculen yontem farki ---
    bias = {k: 0.0 for k, _ in keys}
    spread = None
    mo = os.path.join(dft_dir, "method_offset.json")
    if os.path.exists(mo):
        ref = [r for r in json.load(open(mo)) if r["converged"]]
        pair = [("gap_eV", "ref_g"), ("mu_eA", "ref_mu"), ("alpha_bohr3", "ref_alpha")]
        for dk, rk in pair:
            d = [r[dk] - r[rk] for r in ref if r.get(dk) is not None]
            if d:
                bias[dk] = float(np.mean(d))
                if dk == "gap_eV":
                    spread = (min(d), max(d))

    fig, ax = plt.subplots(1, 3, figsize=(13, 4.2))
    for f in files:
        rs = [r for r in json.load(open(f)) if r["converged"]]
        tag = os.path.basename(f).replace("_dft.json", "").replace("_seed0", "")
        for a, (dk, ck) in zip(ax, keys):
            xs = [r[ck] for r in rs if r.get(dk) is not None]
            ys = [r[dk] - bias[dk] for r in rs if r.get(dk) is not None]
            if xs:
                a.scatter(xs, ys, s=26, alpha=.8, label=tag)
    for a, l, (dk, _) in zip(ax, LBL, keys):
        lo = min(a.get_xlim()[0], a.get_ylim()[0])
        hi = max(a.get_xlim()[1], a.get_ylim()[1])
        a.plot([lo, hi], [lo, hi], "k--", lw=1, zorder=0)
        a.set_xlim(lo, hi); a.set_ylim(lo, hi)
        a.set_xlabel("hedef " + l)
        a.set_ylabel("DFT, kayma duzeltilmis")
        a.set_title(f"kayma {bias[dk]:+.3f} cikarildi", fontsize=9)
    if spread:
        ax[0].set_title(f"kayma {bias['gap_eV']:+.3f} cikarildi — DIKKAT: tutarsiz "
                        f"({spread[0]:+.2f} … {spread[1]:+.2f})", fontsize=8)
    ax[0].legend(fontsize=7)
    fig.suptitle("Sekil 4 — hedef ile bagimsiz DFT, yontem farki duzeltilerek "
                 "(kosegen = tam isabet)")
    fig.tight_layout(); fig.savefig(out, dpi=150); plt.close(fig)


def fig6_ablation(stats, out):
    """JSR ve IKI gecerlilik olcutu birlikte.

    Tablolarla tutarli olmasi icin JSR'nin baglanti-gecerli surumu kullanilir ve
    hem SMILES hem baglanti gecerliligi yan yana cizilir. Onceki surum solda
    JSR_surrogate, sagda yalniz SMILES gecerliligi gosteriyordu; bu, metinlerdeki
    baglanti-duzeyi sayilariyla celisiyordu.
    """
    pm = stats["per_method"]
    names = list(pm)
    v = [pm[n]["JSR_surrogate_conn_pct"][0] for n in names]
    lo = [v[i] - pm[n]["JSR_surrogate_conn_pct"][1] for i, n in enumerate(names)]
    hi = [pm[n]["JSR_surrogate_conn_pct"][2] - v[i] for i, n in enumerate(names)]
    vsmi = [pm[n]["validity_pct"][0] for n in names]
    vcon = [pm[n]["validity_conn_pct"][0] for n in names]
    o = np.argsort(v)[::-1]
    x = np.arange(len(o))

    fig, ax = plt.subplots(1, 2, figsize=(14, 5))
    ax[0].bar(x, [v[i] for i in o],
              yerr=[[lo[i] for i in o], [hi[i] for i in o]],
              capsize=3, color="#1f77b4")
    ax[0].set_ylabel("JSR, baglanti-gecerli (%)")
    ax[0].set_title("ortak basari orani — %95 kumeli bootstrap", fontsize=10)

    ax[1].bar(x - 0.2, [vcon[i] for i in o], 0.4, label="baglanti duzeyi",
              color="#2ca02c")
    ax[1].bar(x + 0.2, [vsmi[i] for i in o], 0.4, label="SMILES duzeyi",
              color="#9467bd")
    ax[1].set_ylabel("kimyasal gecerlilik (%)")
    ax[1].set_title("iki gecerlilik olcutu", fontsize=10)
    ax[1].legend(fontsize=9)

    for a in ax:
        a.set_xticks(x)
        a.set_xticklabels([names[i] for i in o], rotation=40, ha="right", fontsize=8)
        a.grid(axis="y", alpha=.25)
    fig.suptitle("Sekil 6 — benchmark ve ablasyon")
    fig.tight_layout(); fig.savefig(out, dpi=150); plt.close(fig)


def fig5_pareto(chem_dir, out):
    """Tolerans birimine normalize hata uzayi.

    SMILES gecerliligi yerine BAGLANTI gecerliligi kullanilir: SMILES olcutuyle
    uretici yontemlerin 0-2 adayi kaliyor ve gosterge bos serilerle doluyordu.
    Noktasi olmayan yontem gostergeye hic yazilmaz.
    """
    fs = sorted(glob.glob(os.path.join(chem_dir, "*_rows.json")))
    if not fs:
        return
    cfg = json.load(open("configs/targets.json"))
    dl = np.array(cfg["delta"])
    fig, ax = plt.subplots(figsize=(7.5, 6))
    cmap = plt.get_cmap("tab10")
    n_plotted = 0
    for i, f in enumerate(fs):
        rs = [r for r in json.load(open(f)) if r.get("valid_conn", r["valid"])]
        if not rs:
            continue
        e = np.array([[abs(r[f"pred_{t}"] - r[f"c_{t}"]) for t in TARGETS]
                      for r in rs]) / dl
        tag = os.path.basename(f).replace("_rows.json", "")
        ax.scatter(e[:, 0], e[:, 1], s=30, alpha=.7, color=cmap(i % 10),
                   edgecolors="none", label=f"{tag}  (n={len(rs)})")
        n_plotted += 1
    ax.axhline(1, ls="--", c="k", lw=1); ax.axvline(1, ls="--", c="k", lw=1)
    ax.add_patch(plt.Rectangle((0, 0), 1, 1, facecolor="#2ca02c", alpha=.08, zorder=0))
    ax.text(0.5, 0.5, "her iki hedef\nde tolerans icinde", ha="center", va="center",
            fontsize=9, color="#2ca02c", zorder=1)
    ax.set_xlabel(r"$|g-g^*|/\delta_g$"); ax.set_ylabel(r"$|\mu-\mu^*|/\delta_\mu$")
    ax.set_xlim(0, 4); ax.set_ylim(0, 4)
    ax.legend(fontsize=8, loc="upper right", framealpha=.9)
    ax.set_title("Sekil 5 — tolerans birimine normalize hata uzayi\n"
                 "baglanti-gecerli adaylar, vekil tahminci", fontsize=11)
    ax.grid(alpha=.2)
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
