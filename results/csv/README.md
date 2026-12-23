# CSV çıktıları

Bu klasördeki 30 dosya projenin tüm sayısal sonuçlarını içerir. Hepsi UTF-8 kodlu ve
virgülle ayrılmış; Excel, LibreOffice veya pandas ile doğrudan açılır.

Yeniden üretmek için `python src/13_export_csv.py` komutunu çalıştırın.

Boş hücreler kasıtlıdır. Hesaplanamayan veya yakınsamayan bir değer boş bırakılmıştır;
hiçbir yere tahmini sayı yazılmadı.

## Veri seti

| Dosya | İçerik |
|---|---|
| [`00_veri_betimsel.csv`](00_veri_betimsel.csv) | Üç hedefin ve atom sayısının ortalama, standart sapma, medyan, min ve maks değerleri |
| [`01_element_dagilimi.csv`](01_element_dagilimi.csv) | H, C, N, O, S ve Cl atom sayıları ile yüzdeleri |
| [`02_veri_bolumu.csv`](02_veri_bolumu.csv) | Eğitim, doğrulama, test ve dağılım dışı bölümlerin yapı sayıları |
| [`03_hedefler.csv`](03_hedefler.csv) | 18 hedef üçlüsü, ait oldukları bölge ve toleranslar |

## Modeller

| Dosya | İçerik |
|---|---|
| [`04_tahminci_metrikleri.csv`](04_tahminci_metrikleri.csv) | Ridge, RF ve EGNN için MAE, RMSE ve R², test ve dağılım dışı kümelerde |
| [`04b_belirsizlik_kalibrasyonu.csv`](04b_belirsizlik_kalibrasyonu.csv) | Belirsizlik ile hata arasındaki korelasyon ve %90 kapsama |
| [`05_enerji_kuvvet.csv`](05_enerji_kuvvet.csv) | Enerji ve kuvvet ağlarının metrikleri, karşılaştırma için referans kuvvet büyüklükleri |
| [`06_edm_egitim.csv`](06_edm_egitim.csv) | Üç difüzyon modelinin son adımı ve doğrulama kaybı |
| [`06b_edm_egitim_egrisi.csv`](06b_edm_egitim_egrisi.csv) | Eğitim kaybının adım adım seyri, koordinat ve atom türü bileşenleri ayrı |
| [`07_orneklyici_taramasi.csv`](07_orneklyici_taramasi.csv) | CFG ağırlığı ve adım sayısı taraması; w = 3 ve 250 adım buradan seçildi |

## Üretim sonuçları

| Dosya | İçerik |
|---|---|
| [`08_uretim_ozeti.csv`](08_uretim_ozeti.csv) | 13 koşunun geçerlilik, JSR, benzersizlik, yenilik, fingerprint çeşitliliği, çakışma değerleri ve red nedenleri |
| `09_adaylar_<koşu>.csv` | Her koşunun 180 adayının tam dökümü, 13 dosya |

`09_adaylar_*.csv` dosyalarının sütunları: hedef değerleri, vekil tahminleri,
belirsizlikler, tolerans içinde kalıp kalmadığı, geçerlilik, çakışma ve yarıçap
geometrisi, red nedeni ve SMILES.

Koşu adları: `b0_nn`, `b1_conformer`, `b2_uncond`, `b3_cfg` iki tohumla, `b4_fixed`,
`qmudiff` iki tohumla, `abl_nomgda`, `abl_nounc`, `abl_nophys`, `abl_noneq`,
`abl_sub-g-only`.

## Bağımsız DFT doğrulaması

| Dosya | İçerik |
|---|---|
| [`10_dft_sonuclari.csv`](10_dft_sonuclari.csv) | Aday bazında PySCF hesapları: gap, μ, α, HOMO, LUMO, yakınsama durumu ve süre |
| [`11_dft_yontem_farki.csv`](11_dft_yontem_farki.csv) | 6 QM7-X referans molekülünde PySCF ile QM7-X değerlerinin karşılaştırması |
| [`14_dft_ozeti.csv`](14_dft_ozeti.csv) | Yöntem başına DFT hata özeti ve vekil tahmincinin DFT ile uyumu |
| [`15_dft_kayma.csv`](15_dft_kayma.csv) | Ölçülen sistematik kayma: gap +0,465 eV, μ −0,017 e·Å, α −20,26 bohr³ |

Buradaki gap kayması tutarsızdır; molekülden moleküle +0,10 ile +1,19 eV arasında
değişir, bu yüzden sabit bir düzeltme olarak kullanılamaz. μ ve α kaymaları tutarlıdır
ve düzeltme için kullanılabilir.

## İstatistik

| Dosya | İçerik |
|---|---|
| [`12_istatistik_ozeti.csv`](12_istatistik_ozeti.csv) | Yöntem başına %95 güven aralıkları, hypervolume ve bölge kırılımı |
| [`13_permutasyon_testleri.csv`](13_permutasyon_testleri.csv) | Q-MuDiff'e karşı eşli permütasyon testleri, Holm düzeltmeli |

## Birimler

| Simge | Büyüklük | Birim |
|---|---|---|
| `g` | HOMO–LUMO enerji farkı | eV |
| `mu` | Dipol momenti | e·Å |
| `alpha` | İzotropik polarize edilebilirlik | bohr³ |

Hedef toleransları test MAE'sinin 1,5 katı olarak sabitlendi: g için 0,4951 eV, μ için
0,12173 e·Å, α için 1,3711 bohr³.
