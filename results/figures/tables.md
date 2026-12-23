# Tablolar

## Tablo 1 — veri bolumu

| bolum | yapi | denge yapisi |
|---|---|---|
| train | 13388 | 2678 |
| val | 1680 | 336 |
| test | 1945 | 389 |
| ood | 745 | 149 |

## Tablo 2 — tahminci benchmarki (test, fiziksel birim)

| model | MAE g (eV) | MAE mu (e·Å) | MAE alpha (bohr³) |
|---|---|---|---|
| ridge | 0.593 | 0.133 | 1.45 |
| rf | 0.519 | 0.121 | 1.28 |
| EGNN ensemble (test) | 0.330 | 0.081 | 0.91 |
| EGNN ensemble (ood) | 0.520 | 0.109 | 1.00 |

## Tablo 3 — uretim benchmarki

| yontem | n | JSR_vekil % [%95 GA] | gecerlilik % | benzersizlik | yenilik % | uretim s |
|---|---|---|---|---|---|---|
| b0_nn | 180 | 52.2 [36.7, 68.3] | 100.0 | 0.75 | 0.0 | - |
| b1_conformer | 180 | 1.7 [0.0, 3.3] | 100.0 | 0.94 | 0.0 | - |
| abl_nomgda | 180 | 0.0 [0.0, 0.0] | 0.6 | 1.00 | 0.0 | - |
| abl_noneq | 180 | 0.0 [0.0, 0.0] | 0.6 | 1.00 | 0.6 | - |
| abl_nophys | 180 | 0.0 [0.0, 0.0] | 0.0 | 0.00 | 0.0 | - |
| abl_nounc | 180 | 0.0 [0.0, 0.0] | 0.0 | 0.00 | 0.0 | - |
| abl_sub-g-only | 180 | 0.0 [0.0, 0.0] | 0.0 | 0.00 | 0.0 | - |
| b2_uncond | 180 | 0.0 [0.0, 0.0] | 0.0 | 0.00 | 0.0 | - |
| b3_cfg | 360 | 0.0 [0.0, 0.0] | 0.6 | 1.00 | 0.0 | - |
| b4_fixed | 180 | 0.0 [0.0, 0.0] | 0.6 | 1.00 | 0.0 | - |
| qmudiff | 360 | 0.0 [0.0, 0.0] | 0.3 | 1.00 | 0.3 | - |

## Tablo 4 — bagimsiz DFT (PBE0/def2-SVP; QM7-X ayarlarindan farkli)

| yontem | DFT adedi | yakinsama | MAE g (eV) | MAE mu (e·Å) | MAE alpha (bohr³) |
|---|---|---|---|---|---|
| b0_nn | 12 | 1.00 | 0.649 | 0.028 | 25.21 |
| b1_conformer | 12 | 1.00 | 0.991 | 0.270 | 22.41 |
| b3_cfg | 11 | 0.27 | 4.561 | 0.323 | 5.36 |
| qmudiff | 4 | 0.50 | 5.091 | 0.254 | 4.50 |

## Tablo 5 — esli permutasyon testleri (Q-MuDiff'e karsi, Holm)

| karsilastirma | ΔJSR (puan) | p | p_Holm |
|---|---|---|---|
| qmudiff - abl_nomgda | +0.0 | 1.0000 | 1.0000 |
| qmudiff - abl_noneq | +0.0 | 1.0000 | 1.0000 |
| qmudiff - abl_nophys | +0.0 | 1.0000 | 1.0000 |
| qmudiff - abl_nounc | +0.0 | 1.0000 | 1.0000 |
| qmudiff - abl_sub-g-only | +0.0 | 1.0000 | 1.0000 |
| qmudiff - b0_nn | -52.2 | 0.0002 | 0.0020 |
| qmudiff - b1_conformer | -1.7 | 0.2476 | 1.0000 |
| qmudiff - b2_uncond | +0.0 | 1.0000 | 1.0000 |
| qmudiff - b3_cfg | -0.3 | 1.0000 | 1.0000 |
| qmudiff - b4_fixed | +0.0 | 1.0000 | 1.0000 |