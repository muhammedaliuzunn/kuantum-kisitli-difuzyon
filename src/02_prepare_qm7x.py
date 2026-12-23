"""02_prepare_qm7x.py — HDF5'ten hedef cikarma, kalite kontrolu, tekrar temizligi, KUCULTME.

Plan bolum 4. Ham HDF5 (~9.6 GB arsiv / on-disk cok daha buyuk) parca parca okunur;
yalnizca gerekli alanlar float32 olarak kompakt bir .npz'ye yazilir.

Saklanan alanlar:
  Z (int8)  atNUM          atom numarasi
  R (f32)   atXYZ          Angstrom
  g  = HLgap (eV)          [hedef 1]
  mu = |vDIP| (e*A)        [hedef 2]   (DIP skaleri ile capraz dogrulanir)
  a  = mPOL (Bohr^3)       [hedef 3]   (tr(mTPOL)/3 ile capraz dogrulanir)
  eAT (eV)                 atomizasyon enerjisi (bilesimden bagimsiz karsilastirilabilir)
  F (f32) totFOR (eV/A)    fiziksel denetim
  is_eq                    -opt ise 1 (denge), yoksa 0 (denge disi)
  mol_id, conf_id          grup bazli split icin

Kullanim:
  python 02_prepare_qm7x.py --h5 data/raw/1000.hdf5 data/raw/8000.hdf5 \
      --n-noneq 4 --out data/qm7x_small.npz
"""
import argparse, json, os, time
import h5py
import numpy as np

# HDF5'te degerler ~5-6 ondaliga yuvarlanmis; toleranslar yuvarlama duzeyinde secildi
TOL = {"gap": 1e-4, "dip": 1e-3, "pol": 1e-2}


def load_dupmols(path):
    """DupMols.dat: tekrarlanan DENGE yapilari (Geom-mR-iS-cT-opt).

    Kaydin taban kimligi (Geom-mR-iS-cT) dondurulur; bu taban hem denge hem de
    karsilik gelen denge disi yapilarla birlikte atilir (README'deki oneri).
    """
    dup = set()
    if not path or not os.path.exists(path):
        return dup
    for line in open(path):
        tok = line.strip()
        if tok.lower().startswith("geom-m"):
            dup.add(tok[:-4] if tok.endswith("-opt") else tok)
    return dup


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5", nargs="+", required=True)
    ap.add_argument("--dup", default="data/raw/DupMols.dat")
    ap.add_argument("--n-noneq", type=int, default=4,
                    help="her denge yapisi basina saklanacak denge disi yapi")
    ap.add_argument("--max-heavy", type=int, default=7)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default="data/qm7x_small.npz")
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)

    dup = load_dupmols(args.dup)
    print(f"DupMols: {len(dup)} molekul kimligi atlanacak")

    Z, R, g, mu, al, eat, F, iseq, molid, confid, nat = ([] for _ in range(11))
    bad = {"gap": 0, "dip": 0, "pol": 0, "nonfinite": 0, "heavy": 0, "dup": 0}
    t0 = time.time()
    n_seen = 0

    for path in args.h5:
        with h5py.File(path, "r") as f:
            mols = sorted(f.keys(), key=int)
            for mi, m in enumerate(mols):
                grp = f[m]
                names = list(grp.keys())
                opts = [n for n in names if n.endswith("-opt")]
                # her denge yapisi icin kendi sapma ailesini bul
                for opt in opts:
                    base = opt[:-4]            # Geom-mR-iS-cT
                    if base in dup:            # README: tekrarli denge yapilari
                        bad["dup"] += 1; continue
                    fam = [n for n in names
                           if n.startswith(base + "-") and not n.endswith("-opt")]
                    if args.n_noneq > 0 and fam:
                        k = min(args.n_noneq, len(fam))
                        fam = list(rng.choice(fam, size=k, replace=False))
                    else:
                        fam = []
                    for name in [opt] + fam:
                        c = grp[name]
                        n_seen += 1
                        z = np.asarray(c["atNUM"]).astype(np.int8)
                        if int((z > 1).sum()) > args.max_heavy:
                            bad["heavy"] += 1; continue
                        r = np.asarray(c["atXYZ"], dtype=np.float32)
                        gg = float(c["HLgap"][0])
                        eh, el = float(c["eH"][0]), float(c["eL"][0])
                        vd = np.asarray(c["vDIP"], dtype=np.float64)
                        dsc = float(c["DIP"][0])
                        mp = float(c["mPOL"][0])
                        tpol = np.asarray(c["mTPOL"], dtype=np.float64).reshape(3, 3)
                        ea = float(c["eAT"][0])
                        ff = np.asarray(c["totFOR"], dtype=np.float32)
                        vals = np.array([gg, eh, el, dsc, mp, ea])
                        if not (np.isfinite(vals).all() and np.isfinite(r).all()
                                and np.isfinite(ff).all()):
                            bad["nonfinite"] += 1; continue
                        # --- plan bolum 4: capraz tutarlilik denetimleri ---
                        if abs(gg - (el - eh)) > TOL["gap"]:
                            bad["gap"] += 1; continue
                        dnorm = float(np.linalg.norm(vd))
                        if abs(dnorm - dsc) > TOL["dip"]:
                            bad["dip"] += 1; continue
                        if abs(np.trace(tpol) / 3.0 - mp) > TOL["pol"]:
                            bad["pol"] += 1; continue

                        Z.append(z); R.append(r); F.append(ff)
                        g.append(gg); mu.append(dnorm); al.append(mp); eat.append(ea)
                        iseq.append(1 if name.endswith("-opt") else 0)
                        molid.append(int(m)); confid.append(name)
                        nat.append(len(z))
                if (mi + 1) % 100 == 0:
                    print(f"  {os.path.basename(path)} {mi+1}/{len(mols)} molekul, "
                          f"{len(Z)} yapi, {time.time()-t0:.0f}s", flush=True)
        print(f"[ok] {path}: toplam {len(Z)} yapi")

    nmax = max(nat)
    n = len(Z)
    Zp = np.zeros((n, nmax), np.int8)
    Rp = np.zeros((n, nmax, 3), np.float32)
    Fp = np.zeros((n, nmax, 3), np.float32)
    M = np.zeros((n, nmax), np.float32)
    for i, (z, r, ff) in enumerate(zip(Z, R, F)):
        k = len(z)
        Zp[i, :k] = z; Rp[i, :k] = r; Fp[i, :k] = ff; M[i, :k] = 1.0
    # merkezi cikar (plan bolum 7)
    Rp -= (Rp * M[..., None]).sum(1, keepdims=True) / M.sum(1)[:, None, None]
    Rp *= M[..., None]

    out = dict(Z=Zp, R=Rp, F=Fp, mask=M,
               g=np.array(g, np.float32), mu=np.array(mu, np.float32),
               alpha=np.array(al, np.float32), eAT=np.array(eat, np.float32),
               is_eq=np.array(iseq, np.int8), mol_id=np.array(molid, np.int32),
               n_atoms=np.array(nat, np.int16),
               conf_id=np.array(confid, dtype=object))
    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    np.savez_compressed(args.out, **out)
    rep = {"n_structures": int(n), "n_molecules": int(len(set(molid))),
           "n_equilibrium": int(sum(iseq)), "n_seen": n_seen,
           "max_atoms": int(nmax), "rejected": bad,
           "out_mb": round(os.path.getsize(args.out) / 1e6, 1),
           "targets": {"g_eV": [float(np.min(g)), float(np.max(g))],
                       "mu_eA": [float(np.min(mu)), float(np.max(mu))],
                       "alpha_bohr3": [float(np.min(al)), float(np.max(al))]}}
    json.dump(rep, open(args.out.replace(".npz", "_report.json"), "w"), indent=2)
    print(json.dumps(rep, indent=2))


if __name__ == "__main__":
    main()
