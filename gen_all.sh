#!/usr/bin/env bash
# Asama D: tum uretim yontemleri ve ablasyonlar (plan bolum 11-12).
# Ornekleyici ayari dogrulama setiyle secildi: w=3, 250 adim (models/sampler_sweep*.json).
set -uo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=8
G="--n-per-target 10 --steps 250 --batch 36"
M="--ckpt edm_cond_all.pt"

run () { echo "=== $* ==="; python src/07_qmudiff.py "$@" || echo "HATA: $*"; }

# --- referanslar ---
run --mode b2_uncond --ckpt edm_uncond.pt $G                     # B2
run --mode b3_cfg    $M $G                                        # B3 (ana karsilastirma)
run --mode b4_fixed  $M $G                                        # B4 (sabit agirlik)
# --- onerilen yontem ---
run --mode qmudiff   $M $G
# --- ablasyonlar (plan bolum 12) ---
run --mode abl_nomgda $M $G                                       # (i)
run --mode abl_nounc  $M $G                                       # (ii)
run --mode abl_nophys $M $G                                       # (iii)
run --mode abl_noneq  --ckpt edm_cond.pt $G                       # (iv) denge-only uretici
run --mode abl_sub    $M --tag g-only --target-mask 1,0,0 $G      # (v)
# --- ikinci tohum ---
run --mode qmudiff $M --seed 1 $G
run --mode b3_cfg  $M --seed 1 $G
echo "UretimBitti $(date)"
