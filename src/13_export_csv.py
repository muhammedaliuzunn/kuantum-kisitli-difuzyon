"""13_export_csv.py — tum sonuclari CSV olarak disa aktarir.

Uretilenler (results/csv/ altinda):
  00_veri_betimsel.csv        veri setinin betimsel istatistikleri
  01_element_dagilimi.csv     element sayilari ve oranlari
  02_veri_bolumu.csv          train/val/test/ood bolumleri
  03_hedefler.csv             18 hedef uclusu ve toleranslar
  04_tahminci_metrikleri.csv  Ridge / RF / EGNN karsilastirmasi
  05_enerji_kuvvet.csv        enerji ve kuvvet aglarinin metrikleri
  06_edm_egitim.csv           difuzyon modellerinin egitim ozeti
  07_orneklyici_taramasi.csv  CFG w ve adim taramasi
  08_uretim_ozeti.csv         yontem basina kimya denetimi ozeti
  09_adaylar_<yontem>.csv     her yontemin 180 adayinin tam dokumu
  10_dft_sonuclari.csv        bagimsiz DFT hesaplari (aday bazinda)
  11_dft_yontem_farki.csv     QM7-X referans molekulleriyle kalibrasyon
  12_istatistik_ozeti.csv     bootstrap guven araliklari
  13_permutasyon_testleri.csv esli permutasyon + Holm
"""
import csv, glob, json, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qmudiff.data import load_npz, SYMBOL, TARGETS            # noqa: E402

OUT = "results/csv"
UNITS = {"g": "eV", "mu": "e*A", "alpha": "bohr^3"}


def write(name, header, rows):
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, name)
    with open(p, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)
    print(f"  {name:32s} {len(rows):5d} satir")
    return p


def r(x, n=6):
    """None'u bos birakarak yuvarla — tahmin edilmis deger uretme."""
    if x is None:
        return ""
    try:
        if isinstance(x, (bool, np.bool_)):
            return int(x)
        v = float(x)
        return "" if not np.isfinite(v) else round(v, n)
    except (TypeError, ValueError):
        return x


# ---------------------------------------------------------------- veri
def veri():
    d = load_npz("data/qm7x_small.npz")
    n = d["mask"].sum(1)
    rows = []
    for k in ("g", "mu", "alpha"):
        v = np.asarray(d[k], float)
        rows.append([k, UNITS[k], len(v), r(v.mean(), 4), r(v.std(), 4),
                     r(np.median(v), 4), r(v.min(), 4), r(v.max(), 4)])
    rows.append(["atom_sayisi", "adet", len(n), r(n.mean(), 4), r(n.std(), 4),
                 r(np.median(n), 1), int(n.min()), int(n.max())])
    write("00_veri_betimsel.csv",
          ["buyukluk", "birim", "n", "ortalama", "std_sapma", "medyan", "min", "maks"],
          rows)

    Z = d["Z"][d["mask"].astype(bool)]
    uniq, cnt = np.unique(Z, return_counts=True)
    tot = int(cnt.sum())
    order = np.argsort(-cnt)
    write("01_element_dagilimi.csv", ["element", "atom_numarasi", "sayi", "yuzde"],
          [[SYMBOL[int(uniq[i])], int(uniq[i]), int(cnt[i]), r(100 * cnt[i] / tot, 4)]
           for i in order])

    sp = dict(np.load("data/splits/splits.npz"))
    write("02_veri_bolumu.csv", ["bolum", "yapi_sayisi", "denge_yapisi_sayisi"],
          [[b, len(sp[b]), len(sp[b + "_eq"])] for b in ("train", "val", "test", "ood")])


def hedefler():
    cfg = json.load(open("configs/targets.json"))
    tg, lb, dl = cfg["targets"], cfg["labels"], cfg["delta"]
    write("03_hedefler.csv",
          ["hedef_no", "bolge", "g_eV", "mu_eA", "alpha_bohr3",
           "delta_g_eV", "delta_mu_eA", "delta_alpha_bohr3"],
          [[i, lb[i], r(t[0]), r(t[1]), r(t[2]), r(dl[0]), r(dl[1]), r(dl[2])]
           for i, t in enumerate(tg)])


# ---------------------------------------------------------- modeller
def modeller():
    s = json.load(open("models/surrogate_metrics.json"))
    rows = []
    for name, v in s["classical"].items():
        for split in ("test", "ood"):
            if split in v:
                m, rm, r2 = v[split]["MAE"], v[split]["RMSE"], v[split]["R2"]
                rows.append([name, split] + [r(x, 4) for x in (*m, *rm, *r2)])
    for split, v in s["egnn_ensemble"].items():
        m, rm, r2 = v["MAE"], v["RMSE"], v["R2"]
        rows.append(["egnn_ensemble", split] + [r(x, 4) for x in (*m, *rm, *r2)])
    write("04_tahminci_metrikleri.csv",
          ["model", "bolum", "MAE_g_eV", "MAE_mu_eA", "MAE_alpha_bohr3",
           "RMSE_g_eV", "RMSE_mu_eA", "RMSE_alpha_bohr3",
           "R2_g", "R2_mu", "R2_alpha"], rows)

    # belirsizlik kalibrasyonu ayri tabloda (yalnizca EGNN'de var)
    rows = []
    for split, v in s["egnn_ensemble"].items():
        if "unc_err_corr" in v:
            rows.append([split] + [r(x, 4) for x in v["unc_err_corr"]]
                        + [r(x, 4) for x in v["cov90"]])
    if rows:
        write("04b_belirsizlik_kalibrasyonu.csv",
              ["bolum", "korelasyon_g", "korelasyon_mu", "korelasyon_alpha",
               "kapsama90_g", "kapsama90_mu", "kapsama90_alpha"], rows)

    e = json.load(open("models/energy_eval.json"))
    rows = []
    for ck, splits in e.items():
        if ck == "reference":
            continue
        for split, v in splits.items():
            rows.append([ck, split, v["n"], r(v["E_MAE_eV"], 4),
                         r(v["E_MAE_eV_per_atom"], 4), r(v["F_MAE_eV_per_A"], 4),
                         r(v["F_RMSE_eV_per_A"], 4)])
    ref = e.get("reference", {})
    for k, v in ref.items():
        rows.append(["referans_mean_abs_F", k.replace("_mean_abs_F", ""),
                     "", "", "", r(v, 4), ""])
    write("05_enerji_kuvvet.csv",
          ["model", "bolum", "n", "E_MAE_eV", "E_MAE_eV_atom_basina",
           "F_MAE_eV_A", "F_RMSE_eV_A"], rows)

    ozet, egri = [], []
    for f in sorted(glob.glob("models/edm_*_log.json")):
        log = json.load(open(f))
        name = os.path.basename(f).replace("_log.json", "")
        hist = log.get("hist", [])
        ozet.append([name, hist[-1]["step"] if hist else "",
                     r(log.get("val_loss"), 6),
                     r(hist[-1]["loss"], 6) if hist else ""])
        for h in hist:
            egri.append([name, h["step"], r(h["loss"], 6),
                         r(h.get("loss_x"), 6), r(h.get("loss_h"), 6)])
    if ozet:
        write("06_edm_egitim.csv",
              ["model", "son_adim", "val_kaybi", "son_egitim_kaybi"], ozet)
    if egri:
        write("06b_edm_egitim_egrisi.csv",
              ["model", "adim", "kayip", "kayip_koordinat", "kayip_atom_turu"], egri)

    rows = []
    for f in ("models/sampler_sweep.json", "models/sampler_sweep2.json"):
        if not os.path.exists(f):
            continue
        d = json.load(open(f))
        for e2 in (d.get("sweep", []) if isinstance(d, dict) else d):
            rows.append([os.path.basename(f).replace(".json", ""),
                         r(e2.get("w"), 3), e2.get("steps", ""),
                         r(e2.get("valid_conn"), 5), r(e2.get("valid_smiles"), 5),
                         r(e2.get("seconds"), 1)])
    if rows:
        write("07_orneklyici_taramasi.csv",
              ["tarama", "cfg_w", "adim", "gecerli_baglanti", "gecerli_smiles",
               "saniye"], rows)


# ----------------------------------------------------------- uretim
def uretim():
    s = json.load(open("results/chem/chem_summary.json"))
    rows = []
    for tag, v in sorted(s.items()):
        rows.append([tag, v["n"], r(v["validity"], 4), r(v["validity_conn"], 4),
                     r(v["JSR_surrogate"], 4), r(v["JSR_surrogate_conn"], 4),
                     r(v["uniqueness"], 4), r(v["novelty"], 4),
                     r(v.get("fp_diversity"), 4),
                     r(v["per_target_in_tol"][0], 4), r(v["per_target_in_tol"][1], 4),
                     r(v["per_target_in_tol"][2], 4), r(v["mean_max_clash"], 5),
                     r(v["gen_seconds"], 1),
                     v["reasons"].get("ok", 0), v["reasons"].get("disconnected", 0),
                     v["reasons"].get("valence", 0), v["reasons"].get("charged", 0),
                     v["reasons"].get("bondorder:ValueError", 0)])
    write("08_uretim_ozeti.csv",
          ["kosu", "n", "gecerlilik_smiles", "gecerlilik_baglanti",
           "JSR_vekil_yuzde", "JSR_vekil_baglanti_yuzde", "benzersizlik", "yenilik", "fp_cesitlilik",
           "tol_ici_g", "tol_ici_mu", "tol_ici_alpha", "ort_max_cakisma_A",
           "uretim_saniye", "neden_ok", "neden_kopuk", "neden_valans",
           "neden_yuklu", "neden_bag_derecesi"], rows)

    hdr = ["aday_no", "hedef_no", "bolge", "atom_sayisi",
           "hedef_g_eV", "hedef_mu_eA", "hedef_alpha_bohr3",
           "tahmin_g_eV", "tahmin_mu_eA", "tahmin_alpha_bohr3",
           "sigma_g", "sigma_mu", "sigma_alpha",
           "tol_ici_g", "tol_ici_mu", "tol_ici_alpha",
           "gecerli_smiles", "gecerli_baglanti", "ortak_basari",
           "ortak_basari_baglanti", "yeni", "min_mesafe_A", "max_cakisma_A",
           "yaricap_A", "red_nedeni", "smiles"]
    for f in sorted(glob.glob("results/chem/*_rows.json")):
        tag = os.path.basename(f).replace("_rows.json", "")
        rs = json.load(open(f))
        rows = [[x["idx"], x["target_idx"], x["region"], x["n_atoms"],
                 r(x["c_g"]), r(x["c_mu"]), r(x["c_alpha"]),
                 r(x["pred_g"]), r(x["pred_mu"]), r(x["pred_alpha"]),
                 r(x["sig_g"]), r(x["sig_mu"]), r(x["sig_alpha"]),
                 r(x["in_tol"][0]), r(x["in_tol"][1]), r(x["in_tol"][2]),
                 r(x["valid"]), r(x.get("valid_conn")), r(x["joint_surrogate"]),
                 r(x.get("joint_surrogate_conn")), r(x["novel"]),
                 r(x["min_dist"], 4), r(x["max_clash"], 4), r(x["radius"], 4),
                 x["reason"], x["smiles"] or ""] for x in rs]
        write(f"09_adaylar_{tag}.csv", hdr, rows)


# -------------------------------------------------------------- dft
def dft():
    rows = []
    for f in sorted(glob.glob("results/dft/*_dft.json")):
        tag = os.path.basename(f).replace("_dft.json", "")
        for x in json.load(open(f)):
            rows.append([tag, x["idx"], x.get("sample", ""), x.get("region", ""),
                         x["n_atoms"], r(x["converged"]),
                         r(x.get("gap_eV"), 5), r(x.get("mu_eA"), 5),
                         r(x.get("alpha_bohr3"), 4),
                         r(x.get("homo_eV"), 5), r(x.get("lumo_eV"), 5),
                         r(x["c_g"]), r(x["c_mu"]), r(x["c_alpha"]),
                         r(x["pred_g"]), r(x["pred_mu"]), r(x["pred_alpha"]),
                         r(x.get("seconds"), 1), x.get("error") or "",
                         x.get("smiles") or ""])
    if rows:
        write("10_dft_sonuclari.csv",
              ["kosu", "aday_no", "secim", "bolge", "atom_sayisi", "yakinsadi",
               "dft_gap_eV", "dft_mu_eA", "dft_alpha_bohr3", "dft_homo_eV",
               "dft_lumo_eV", "hedef_g_eV", "hedef_mu_eA", "hedef_alpha_bohr3",
               "vekil_g_eV", "vekil_mu_eA", "vekil_alpha_bohr3",
               "saniye", "hata", "smiles"], rows)

    p = "results/dft/method_offset.json"
    if os.path.exists(p):
        rows = []
        for x in json.load(open(p)):
            a = x.get("alpha_bohr3")
            rows.append([x["idx"], x["n_atoms"], r(x["converged"]),
                         r(x.get("gap_eV"), 5), r(x["ref_g"], 5),
                         r(x.get("mu_eA"), 5), r(x["ref_mu"], 5),
                         r(a, 4), r(x["ref_alpha"], 4),
                         r(None if x.get("gap_eV") is None else x["gap_eV"] - x["ref_g"], 5),
                         r(None if x.get("mu_eA") is None else x["mu_eA"] - x["ref_mu"], 5),
                         r(None if a is None else a - x["ref_alpha"], 4)])
        write("11_dft_yontem_farki.csv",
              ["molekul_no", "atom_sayisi", "yakinsadi",
               "pyscf_gap_eV", "qm7x_gap_eV", "pyscf_mu_eA", "qm7x_mu_eA",
               "pyscf_alpha_bohr3", "qm7x_alpha_bohr3",
               "fark_gap_eV", "fark_mu_eA", "fark_alpha_bohr3"], rows)


# -------------------------------------------------------- istatistik
def istatistik():
    if not os.path.exists("results/stats.json"):
        return
    s = json.load(open("results/stats.json"))
    rows = []
    for m, v in sorted(s["per_method"].items(),
                       key=lambda kv: -kv[1]["JSR_surrogate_conn_pct"][0]):
        j, jc = v["JSR_surrogate_pct"], v["JSR_surrogate_conn_pct"]
        vp, vc = v["validity_pct"], v["validity_conn_pct"]
        br = v.get("by_region", {})
        rows.append([m, v["n"], r(j[0], 3), r(j[1], 3), r(j[2], 3),
                     r(jc[0], 3), r(jc[1], 3), r(jc[2], 3),
                     r(vp[0], 3), r(vp[1], 3), r(vp[2], 3),
                     r(vc[0], 3), r(vc[1], 3), r(vc[2], 3),
                     r(v["uniqueness"], 4), r(v["novelty_pct"], 3),
                     r(v["per_target_in_tol_pct"][0], 3),
                     r(v["per_target_in_tol_pct"][1], 3),
                     r(v["per_target_in_tol_pct"][2], 3),
                     r(v.get("hypervolume_surrogate"), 4),
                     r(v["mean_max_clash_A"], 5),
                     r(br.get("center"), 3), r(br.get("sparse"), 3),
                     r(br.get("conflict"), 3)])
    write("12_istatistik_ozeti.csv",
          ["yontem", "n", "JSR_yuzde", "JSR_GA_alt", "JSR_GA_ust",
           "JSRconn_yuzde", "JSRconn_GA_alt", "JSRconn_GA_ust",
           "gecerlilik_yuzde", "gecerlilik_GA_alt", "gecerlilik_GA_ust",
           "gecerlilik_conn_yuzde", "gecerlilik_conn_GA_alt", "gecerlilik_conn_GA_ust",
           "benzersizlik", "yenilik_yuzde",
           "tol_ici_g_yuzde", "tol_ici_mu_yuzde", "tol_ici_alpha_yuzde",
           "hypervolume", "ort_max_cakisma_A",
           "JSR_center", "JSR_sparse", "JSR_conflict"], rows)

    if s.get("tests"):
        write("13_permutasyon_testleri.csv",
              ["karsilastirilan", "referans", "delta_JSR_puan", "p", "p_holm"],
              [[k, "qmudiff", r(v["delta_JSR_pct"], 4), r(v["p"], 5),
                r(v["p_holm"], 5)]
               for k, v in sorted(s["tests"].items(), key=lambda kv: kv[1]["p"])])

    if s.get("dft"):
        write("14_dft_ozeti.csv",
              ["yontem", "dft_aday", "yakinsayan", "yakinsama_orani",
               "MAE_gap_eV", "RMSE_gap_eV", "MAE_mu_eA", "MAE_alpha_bohr3",
               "n_alpha", "vekil_vs_dft_MAE_gap_eV", "vekil_vs_dft_MAE_mu_eA"],
              [[k, v["n_dft"], v["n_converged"], r(v["convergence_rate"], 4),
                r(v["MAE_gap_eV"], 4), r(v["RMSE_gap_eV"], 4), r(v["MAE_mu_eA"], 4),
                r(v["MAE_alpha_bohr3"], 4), v["n_alpha"],
                r(v["surrogate_vs_dft_MAE_gap_eV"], 4),
                r(v["surrogate_vs_dft_MAE_mu_eA"], 4)]
               for k, v in sorted(s["dft"].items())])

    if s.get("method_offset"):
        mo = s["method_offset"]
        write("15_dft_kayma.csv", ["buyukluk", "birim", "kayma", "n_molekul"],
              [["gap", "eV", r(mo["gap_bias_eV"], 5), mo["n"]],
               ["mu", "e*A", r(mo["mu_bias_eA"], 5), mo["n"]],
               ["alpha", "bohr^3", r(mo["alpha_bias_bohr3"], 4), mo["n"]]])


def main():
    os.makedirs(OUT, exist_ok=True)
    print("CSV disa aktarimi -> " + OUT)
    veri(); hedefler(); modeller(); uretim(); dft(); istatistik()
    print(f"\ntoplam {len(os.listdir(OUT))} dosya")


if __name__ == "__main__":
    main()
