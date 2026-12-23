# CSV çıktıları — indeks

Bu klasördeki 30 dosya, projenin tüm sayısal sonuçlarını içerir. Hepsi UTF-8 kodlu,
virgülle ayrılmış ve Excel / LibreOffice / pandas ile doğrudan açılır.

Yeniden üretmek için: `python src/13_export_csv.py`

> **Boş hücreler kasıtlıdır.** Hesaplanamayan veya yakınsamayan bir değer boş bırakılır;
> hiçbir yere tahmini sayı yazılmamıştır.

## Veri seti

| Dosya | İçerik |
|---|---|
| [`00_veri_betimsel.csv`](00_veri_betimsel.csv) | Üç hedefin ve atom sayısının ortalama, std, medyan, min, maks değerleri |
| [`01_element_dagilimi.csv`](01_element_dagilimi.csv) | H, C, N, O, S, Cl atom sayıları ve yüzdeleri |
| [`02_veri_bolumu.csv`](02_veri_bolumu.csv) | train / val / test / ood bölümlerinin yapı sayıları |
| [`03_hedefler.csv`](03_hedefler.csv) | 18 hedef üçlüsü, bölgeleri (center/sparse/conflict) ve toleranslar |

## Modeller

| Dosya | İçerik |
|---|---|
| [`04_tahminci_metrikleri.csv`](04_tahminci_metrikleri.csv) | Ridge / RF / EGNN için MAE, RMSE, R² (test ve OOD) |
| [`04b_belirsizlik_kalibrasyonu.csv`](04b_belirsizlik_kalibrasyonu.csv) | Belirsizlik–hata korelasyonu ve %90 kapsama |
| [`05_enerji_kuvvet.csv`](05_enerji_kuvvet.csv) | Enerji ve kuvvet ağlarının metrikleri + referans kuvvet büyüklükleri |
| [`06_edm_egitim.csv`](06_edm_egitim.csv) | Üç difüzyon modelinin son adımı ve doğrulama kaybı |
| [`06b_edm_egitim_egrisi.csv`](06b_edm_egitim_egrisi.csv) | Eğitim kaybının adım adım seyri (koordinat ve atom türü ayrı) |
| [`07_orneklyici_taramasi.csv`](07_orneklyici_taramasi.csv) | CFG ağırlığı ve adım sayısı taraması — w = 3, 250 adım buradan seçildi |

## Üretim sonuçları

| Dosya | İçerik |
|---|---|
| [`08_uretim_ozeti.csv`](08_uretim_ozeti.csv) | 13 koşunun geçerlilik, JSR, benzersizlik, yenilik, çakışma ve red nedenleri |
| `09_adaylar_<koşu>.csv` | **Her koşunun 180 adayının tam dökümü** (13 dosya) |

`09_adaylar_*.csv` sütunları: hedef değerleri, vekil tahminleri, belirsizlikler,
tolerans içi kalma, geçerlilik, çakışma/yarıçap geometrisi, red nedeni ve SMILES.

Koşular: `b0_nn`, `b1_conformer`, `b2_uncond`, `b3_cfg` (2 tohum), `b4_fixed`,
`qmudiff` (2 tohum), `abl_nomgda`, `abl_nounc`, `abl_nophys`, `abl_noneq`, `abl_sub-g-only`.

## Bağımsız DFT doğrulaması

| Dosya | İçerik |
|---|---|
| [`10_dft_sonuclari.csv`](10_dft_sonuclari.csv) | Aday bazında PySCF hesapları: gap, μ, α, HOMO, LUMO, yakınsama, süre |
| [`11_dft_yontem_farki.csv`](11_dft_yontem_farki.csv) | 6 QM7-X referans molekülü — PySCF ile QM7-X değerlerinin karşılaştırması |
| [`14_dft_ozeti.csv`](14_dft_ozeti.csv) | Yöntem başına DFT hata özeti + vekil ↔ DFT uyumu |
| [`15_dft_kayma.csv`](15_dft_kayma.csv) | Ölçülen sistematik kayma: gap +0,465 eV, μ −0,017 e·Å, α −20,26 bohr³ |

> **Önemli:** `15_dft_kayma.csv`'deki gap kayması **tutarsızdır** (molekülden moleküle
> +0,10 … +1,19 eV). μ ve α kaymaları tutarlıdır ve düzeltme için kullanılabilir.

## İstatistik

| Dosya | İçerik |
|---|---|
| [`12_istatistik_ozeti.csv`](12_istatistik_ozeti.csv) | Yöntem başına %95 güven aralıkları, hypervolume, bölge kırılımı |
| [`13_permutasyon_testleri.csv`](13_permutasyon_testleri.csv) | Q-MuDiff'e karşı eşli permütasyon testleri, Holm düzeltmeli |

## Birimler

| Simge | Büyüklük | Birim |
|---|---|---|
| `g` | HOMO–LUMO enerji farkı | eV |
| `mu` | Dipol momenti | e·Å |
| `alpha` | İzotropik polarize edilebilirlik | bohr³ |
| `delta` | Hedef toleransı (1,5 × test MAE) | 0,4951 eV / 0,12173 e·Å / 1,3711 bohr³ |
