#!/usr/bin/env bash
# Q-MuDiff pilot — plan bolum 15'teki yurutme sirasi (Asama A-E).
# Her asama kucuk pilotta calisir; bir sonrakine dogrulanmis ciktiyla gecilir.
set -euo pipefail
cd "$(dirname "$0")"

# ---- Asama A: veri ----
python src/01_download_verify.py --files 8000.xz 1000.xz --out data/raw
python src/02_prepare_qm7x.py --h5 data/raw/1000.hdf5 data/raw/8000.hdf5 \
    --n-noneq 4 --out data/qm7x_small.npz
python src/03_split_groups.py --data data/qm7x_small.npz --out data/splits

# ---- Asama B: tahminciler ----
python src/04_train_surrogates.py --steps 2500 --ensemble 3 --out models
python src/05_train_energy_force.py --steps 2500 --out models
python src/05_train_energy_force.py --steps 1500 --eq-only --tag energy_eq --out models
# atom basina enerji/kuvvet metrikleri — iki kontrol noktasini karsilastirir
python src/05b_eval_energy.py

# ---- Asama C: temel difuzyon ----
python src/06_train_edm.py --steps 8000  --tag edm_cond   --out models
python src/06_train_edm.py --steps 4000  --tag edm_uncond --unconditional --out models
python src/06b_make_targets.py --n 18 --factor 1.5 --out configs/targets.json

# ---- Asama D: uretim + benchmark + ablasyon ----
# FIILEN CALISTIRILAN AYARLAR (06c_sweep_sampler.py ile dogrulama hedefleri
# uzerinde secildi: CFG w=3.0, 250 adim). Yontem basina 18 hedef x 10 = 180 aday.
G="--n-per-target 10 --steps 250 --batch 36"
M="--ckpt edm_cond_all.pt"        # tum veriyle egitilmis kosullu EDM
python src/08_generate_baselines.py --mode b0_nn        --n-per-target 10
python src/08_generate_baselines.py --mode b1_conformer --n-per-target 10
python src/07_qmudiff.py --mode b2_uncond  --ckpt edm_uncond.pt $G
python src/07_qmudiff.py --mode b3_cfg     $M $G
python src/07_qmudiff.py --mode b4_fixed   $M $G
python src/07_qmudiff.py --mode qmudiff    $M $G
python src/07_qmudiff.py --mode abl_nomgda $M $G   # tanimi geregi b4_fixed ile ozdes
python src/07_qmudiff.py --mode abl_nounc  $M $G
python src/07_qmudiff.py --mode abl_nophys $M $G
python src/07_qmudiff.py --mode abl_noneq  --ckpt edm_cond.pt $G  # yalniz denge verisi
python src/07_qmudiff.py --mode abl_sub --tag g-only --target-mask 1,0,0 $M $G
python src/07_qmudiff.py --mode qmudiff --seed 1 $M $G
python src/07_qmudiff.py --mode b3_cfg  --seed 1 $M $G

# ---- Asama E: kimya, bagimsiz DFT, istatistik, figurler ----
python src/09_validate_chemistry.py --results "results/*_seed*.npz" --out results/chem
# DFT adaylari baglanti-gecerlilik olcutuyle secilir: SMILES-gecerli aday sayisi
# uretici yontemlerde 0-2 oldugundan --valid-key valid var ile orneklem bos kalir.
# --reference 6: QM7-X test molekulleriyle yontem farki kalibrasyonu.
python src/10_run_dft.py --rows results/chem/qmudiff_seed0_rows.json \
    results/chem/b3_cfg_seed0_rows.json results/chem/b0_nn_seed0_rows.json \
    results/chem/b1_conformer_seed0_rows.json \
    --valid-key valid_conn --n-top 6 --n-random 6 --pol-limit 4 --reference 6
python src/11_statistics.py
python src/12_figures_tables.py
python src/13_export_csv.py
