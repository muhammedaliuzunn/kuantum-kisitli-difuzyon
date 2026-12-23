"""10_run_dft.py — adaylarin BAGIMSIZ kuantum dogrulamasi (plan bolum 13).

Bu pilotta FHI-aims yerine PySCF (PBE0/def2-SVP) kullanilir. YONTEM FARKI ACIKTIR:
  * QM7-X: PBE0+MBD, tight/FHI-aims sayisal temel fonksiyonlari.
  * Burada: PBE0, def2-SVP Gauss temel seti, MBD yok.
  * Polarize edilebilirlik QM7-X'te SCS/MBD tanimiyla verilir; burada sonlu alan
    DFT turevidir. Plan uyarinca bu ikisi birebir ozdes kabul EDILMEZ; fark
    referans molekuller uzerinde olculup raporlanir (--reference ile).
Yakinsamayan hesaplar basarisiz/eksik olarak kaydedilir.
"""
import argparse, json, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qmudiff.data import SYMBOL, load_npz, TARGETS            # noqa: E402

HARTREE_EV = 27.211386245988
BOHR_A = 0.529177210903
DEBYE_TO_EA = 1.0 / 4.8032047


def single_point(Z, R, basis="def2-svp", xc="pbe0", do_pol=True, field=0.002,
                 max_cycle=120):
    """-> dict(gap_eV, mu_eA, alpha_bohr3, converged, seconds)"""
    from pyscf import gto, dft
    t0 = time.time()
    atoms = [(SYMBOL[int(z)], tuple(float(v) for v in r)) for z, r in zip(Z, R)]
    out = {"converged": False, "gap_eV": None, "mu_eA": None,
           "alpha_bohr3": None, "error": None}
    try:
        mol = gto.M(atom=atoms, basis=basis, unit="Angstrom", charge=0, spin=0,
                    verbose=0)
    except Exception as e:                                       # noqa: BLE001
        out["error"] = f"mol:{type(e).__name__}"; return out
    try:
        mf = dft.RKS(mol, xc=xc).density_fit()
        mf.max_cycle = max_cycle
        mf.conv_tol = 1e-8
        mf.kernel()
        if not mf.converged:
            mf = mf.newton(); mf.kernel()
        out["converged"] = bool(mf.converged)
        mo_e, occ = mf.mo_energy, mf.mo_occ
        homo = mo_e[occ > 0].max(); lumo = mo_e[occ == 0].min()
        out["gap_eV"] = float((lumo - homo) * HARTREE_EV)
        out["homo_eV"] = float(homo * HARTREE_EV)
        out["lumo_eV"] = float(lumo * HARTREE_EV)
        dip = mf.dip_moment(unit="Debye", verbose=0)
        out["mu_eA"] = float(np.linalg.norm(dip) * DEBYE_TO_EA)
        if do_pol and out["converged"]:
            out["alpha_bohr3"] = finite_field_alpha(mol, xc, field, max_cycle)
    except Exception as e:                                       # noqa: BLE001
        out["error"] = f"scf:{type(e).__name__}"
    out["seconds"] = round(time.time() - t0, 1)
    return out


def finite_field_alpha(mol, xc, field, max_cycle):
    """Sonlu alan: alpha_xx = -d^2E/dEx^2 ~ (mu(+F)-mu(-F))/(2F), izotropik iz/3."""
    from pyscf import dft
    import numpy as _np
    r_int = mol.intor("int1e_r", comp=3)
    h0 = mol.intor_symmetric("int1e_kin") + mol.intor_symmetric("int1e_nuc")
    diag = []
    for ax in range(3):
        mus = []
        for sgn in (+1, -1):
            mf = dft.RKS(mol, xc=xc).density_fit()
            mf.max_cycle = max_cycle; mf.verbose = 0
            E = _np.zeros(3); E[ax] = sgn * field
            mf.get_hcore = lambda *a, _h=h0, _E=E: _h + _np.einsum("x,xij->ij", _E, r_int)
            mf.kernel()
            if not mf.converged:
                return None
            # elektronik dipol (a.u.), cekirdek katkisi sabit -> farkta duser
            dm = mf.make_rdm1()
            mu_el = -_np.einsum("xij,ji->x", r_int, dm).real
            mus.append(mu_el[ax])
        diag.append((mus[0] - mus[1]) / (2 * field))
    return float(_np.mean(diag))                                  # bohr^3


def pick(rows, n_random, n_top, seed=0, key="valid"):
    rng = np.random.default_rng(seed)
    valid = [r for r in rows if r.get(key)]
    if not valid:
        return []
    # ust sirali: vekil tahmin hatasi tolerans-normalize en kucuk olanlar
    def score(r):
        return max(abs(r[f"pred_{t}"] - r[f"c_{t}"]) for t in TARGETS)
    top = sorted(valid, key=score)[:n_top]
    rest = [r for r in valid if r not in top]
    rnd = list(rng.choice(rest, size=min(n_random, len(rest)), replace=False)) if rest else []
    for r in top:
        r["_sample"] = "top"
    for r in rnd:
        r["_sample"] = "random"
    return top + rnd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rows", nargs="+", required=True, help="09 ciktisi *_rows.json")
    ap.add_argument("--results-dir", default="results")
    ap.add_argument("--out", default="results/dft")
    ap.add_argument("--n-random", type=int, default=10)
    ap.add_argument("--n-top", type=int, default=10)
    ap.add_argument("--basis", default="def2-svp")
    ap.add_argument("--no-pol", action="store_true")
    ap.add_argument("--pol-limit", type=int, default=6,
                    help="polarize edilebilirlik hesaplanacak aday sayisi (yontem basina)")
    ap.add_argument("--reference", type=int, default=0,
                    help="QM7-X test molekullerinden kac tanesi ayni ayarla hesaplansin "
                         "(yontem farkini olcmek icin)")
    ap.add_argument("--data", default="data/qm7x_small.npz")
    ap.add_argument("--splits", default="data/splits")
    ap.add_argument("--valid-key", default="valid", choices=["valid", "valid_conn"],
                    help="adaylari hangi gecerlilik olcutuyle secelim")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    # --- yontem farki kalibrasyonu: QM7-X referans molekulleri ---
    if args.reference:
        d = load_npz(args.data)
        sp = dict(np.load(os.path.join(args.splits, "splits.npz")))
        rng = np.random.default_rng(0)
        sel = rng.choice(sp["test_eq"], size=args.reference, replace=False)
        ref = []
        for j in sel:
            k = int(d["mask"][j].sum())
            r = single_point(d["Z"][j][:k], d["R"][j][:k], args.basis,
                             do_pol=not args.no_pol)
            r.update(ref_g=float(d["g"][j]), ref_mu=float(d["mu"][j]),
                     ref_alpha=float(d["alpha"][j]), idx=int(j), n_atoms=k)
            ref.append(r)
            print("ref", j, r.get("gap_eV"), r["ref_g"], r.get("mu_eA"), r["ref_mu"],
                  r.get("alpha_bohr3"), r["ref_alpha"], flush=True)
        json.dump(ref, open(os.path.join(args.out, "method_offset.json"), "w"), indent=2)

    all_out = {}
    for rf in args.rows:
        tag = os.path.basename(rf).replace("_rows.json", "")
        rows = json.load(open(rf))
        npz = np.load(os.path.join(args.results_dir, tag + ".npz"), allow_pickle=True)
        Z, R = npz["Z"], npz["R"]
        cand = pick(rows, args.n_random, args.n_top, key=args.valid_key)
        res = []
        for i, r in enumerate(cand):
            k = r["n_atoms"]
            do_pol = (not args.no_pol) and i < args.pol_limit
            q = single_point(Z[r["idx"]][:k], R[r["idx"]][:k], args.basis, do_pol=do_pol)
            q.update(idx=r["idx"], sample=r["_sample"], region=r["region"],
                     smiles=r["smiles"], n_atoms=k,
                     **{f"c_{t}": r[f"c_{t}"] for t in TARGETS},
                     **{f"pred_{t}": r[f"pred_{t}"] for t in TARGETS})
            res.append(q)
            print(f"[{tag}] {i+1}/{len(cand)} conv={q['converged']} "
                  f"gap={q['gap_eV']} mu={q['mu_eA']} a={q['alpha_bohr3']} "
                  f"{q.get('seconds')}s", flush=True)
        json.dump(res, open(os.path.join(args.out, f"{tag}_dft.json"), "w"), indent=2)
        all_out[tag] = len(res)
    print(json.dumps(all_out, indent=2))


if __name__ == "__main__":
    main()
