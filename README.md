# Q-MuDiff pilot — QM7-X tabanlı kuantum kısıtlı çok hedefli difüzyon

**Proje ekibi**

| Ad Soyad | Numara |
|---|---|
| Muhammed Ali UZUN | 2520220010 |
| Bahar DİREK | 2520220007 |

Bu depo, `QM7X_Kuantum_Kisitli_Difuzyon_Arastirma_Plani.pdf` içindeki araştırma
protokolünün **çalıştırılabilir pilot uygulamasıdır**. Plandaki modül numaraları
birebir korunmuştur.

## Depo yapısı

| Klasör | İçerik |
|---|---|
| [`src/`](src/) | **Yazılım analiz modülleri** — numaralandırılmış 14 aşama (01–13) |
| [`src/qmudiff/`](src/qmudiff/) | Çekirdek kütüphane: EGNN, difüzyon, yönlendirme, kimya |
| [`results/`](results/) | **Sonuç modülü** — üretilen adaylar, kimya denetimi, DFT, istatistik |
| [`results/csv/`](results/csv/) | **Tüm CSV çıktıları** (30 dosya) |
| [`results/figures/`](results/figures/) | **Figürler** (Şekil 2–6) ve `tables.md` |
| [`configs/`](configs/) | Hedef üçlüleri ve toleranslar |
| [`data/`](data/) | Küçültülmüş veri seti (ham veri depoda değildir, aşağıya bakın) |
| [`RAPOR.md`](RAPOR.md) | **Tam sonuç raporu (13 bölüm)** |

> **Sonuçlar için: [`RAPOR.md`](RAPOR.md).**
>
> Kısa özet: veri boru hattı ve vekil tahminciler çalışıyor (EGNN topluluğu test MAE
> 0,330 eV / 0,081 e·Å / 0,914 bohr³). **Üretici kol çalışmıyor** — CPU ölçeğinde
> eğitilen difüzyon modelleri anlamlı sayıda geçerli molekül üretmiyor (%70–96 kopuk
> fragman), bu yüzden Q-MuDiff'in tabanlara üstünlüğü bu pilotta gösterilememiştir.
> İstatistiksel olarak anlamlı tek karşılaştırma, B0 erişim tabanının Q-MuDiff'i
> 52,2 puan geçmesidir (p_Holm = 0,002).

## Kurulum

```powershell
pip install numpy scipy pandas h5py torch scikit-learn rdkit pyscf matplotlib
```

PyTorch Geometric, XGBoost, ASE ve FHI-aims kullanılmamıştır (gerekçeler aşağıda).

## Çalıştırma

```powershell
bash run_all.sh
```

Aşamalar (plan bölüm 15): A veri → B tahminciler → C temel difüzyon →
D Q-MuDiff + benchmark → E bağımsız kuantum doğrulama + istatistik.

## Modüller

| Dosya | İşlev |
|---|---|
| `src/01_download_verify.py` | Zenodo 4288677 indirme, MD5, XZ açma, manifest |
| `src/02_prepare_qm7x.py` | HDF5 → kompakt `.npz`; çapraz tutarlılık denetimleri; **veri küçültme** |
| `src/03_split_groups.py` | Molekül bazlı %80/%10/%10 + OOD bileşim ailesi; train-only normalizasyon |
| `src/04_train_surrogates.py` | Ridge / RandomForest (Coulomb özdeğerleri) + çok görevli EGNN deep ensemble |
| `src/05_train_energy_force.py` | Enerji (eAT) + konservatif kuvvet (`F = -∇E`) |
| `src/06_train_edm.py` | Koşullu / koşulsuz E(3)-eşdeğişimli difüzyon, CFG |
| `src/06b_make_targets.py` | Hedef üçlüleri (merkez / seyrek / çatışma) ve toleransları sabitler |
| `src/07_qmudiff.py` | Q-MuDiff örnekleme: MGDA + belirsizlik + fizik gradyanı; B2–B4 ve ablasyonlar |
| `src/08_generate_baselines.py` | B0 en yakın komşu, B1′ konformer referansı |
| `src/09_validate_chemistry.py` | RDKit bağ/valans/yük/bağlantılılık, benzersizlik, yenilik, çakışma |
| `src/10_run_dft.py` | **Bağımsız** DFT doğrulaması (PySCF PBE0/def2-SVP, sonlu alan α) |
| `src/11_statistics.py` | JSR, MAE/RMSE, kümeli bootstrap, eşli permütasyon, Holm, hypervolume |
| `src/12_figures_tables.py` | Şekil 2–6 ve Tablo 1–5 |
| `src/13_export_csv.py` | Tüm sonuçların CSV olarak dışa aktarımı (`results/csv/`) |
| `src/qmudiff/` | EGNN, difüzyon, tahminciler, MGDA/fizik yönlendirmesi, RDKit yardımcıları |

## Veri küçültme (planın 3–4. bölümleri)

Zenodo arşivinin tamamı ~9,6 GB sıkıştırılmış. Pilotta `1000.xz` + `8000.xz`
indirildi (≈805 MB, MD5 doğrulandı), açılmış HDF5 7,36 GB. Küçültme:

* yalnızca gerekli 10 alan okunur (42 özellikten),
* her denge yapısı için **1 denge + 4 rastgele denge dışı** yapı tutulur,
* koordinat/kuvvet `float32`, atom numarası `int8`, merkez çıkarılmış, maskeli,
* README'deki `DupMols.dat` tekrarları atılır,
* `HLgap ↔ eL−eH`, `DIP ↔ ‖vDIP‖`, `mPOL ↔ tr(mTPOL)/3` çapraz denetimleri uygulanır.

Sonuç: **7,36 GB → 6,4 MB** (`data/qm7x_small.npz`), 17 758 yapı / 1 138 molekül,
3 552 denge yapısı. Rapor: `data/qm7x_small_report.json`.

> **Ham veri bu depoda değildir.** `data/raw/` yaklaşık 17 GB tutar ve `.gitignore`
> ile dışarıda bırakılmıştır. Yeniden indirmek için:
> `python src/01_download_verify.py` (Zenodo 4288677, MD5 doğrulamalı).
> Depodaki küçültülmüş `data/qm7x_small.npz` tüm analizleri tekrarlamak için yeterlidir.

## Plandan sapmalar (donanım kısıtı: CPU, 8 iş parçacığı, GPU yok)

Bunlar gizlenmemesi gereken sınırlılıklardır; sonuç dosyalarında da belirtilir.

1. **Ölçek**: plan 4,2 M yapıdan tüm uygun eğitim gruplarına ölçeklemeyi öngörür;
   burada yalnızca pilot alt küme eğitildi.
2. **Tohum sayısı**: plan ≥3 bağımsız eğitim tohumu ister; burada difüzyon tek
   tohumla eğitildi, örnekleme 2 tohumla yapıldı.
3. **Aday sayısı**: hedef başına 100 yerine 10 aday.
4. **B1 (GraphVAE+ETKDG) ve B5 (flow matching)** eğitilmedi; B1 yerine konformer
   tabanlı ucuz bir vekil (B1′) raporlanır.
5. **DFT**: FHI-aims PBE0+MBD/tight yerine PySCF PBE0/def2-SVP. Yöntem farkı
   `--reference` ile QM7-X test molekülleri üzerinde ölçülür ve raporlanır;
   polarize edilebilirlik QM7-X'te SCS/MBD tanımlıdır, burada sonlu alan DFT
   türevidir — **özdeş kabul edilmez**.
6. **Geometri gevşetmesi ve frekans analizi** yapılmadı (tek nokta hesabı).
7. **Kategorik atom türü difüzyonu** ayrı deney olarak bırakıldı; EDM'in sürekli
   one-hot yaklaşımı kullanıldı, son adımda argmax ile ayrıklaştırıldı.
8. **Konformal kalibrasyon** uygulanmadı; belirsizlik-hata ilişkisi ve %90 kapsama
   raporlanır.
9. **DDIM yerine ancestral DDPM** örnekleyici kullanıldı; DDIM formu bu ᾱ programında
   sayısal olarak ıraksıyordu (ayrıntı: `RAPOR.md` §5).
10. **Gap için yöntem farkı düzeltmesi uygulanamadı**: kayma molekülden moleküle
    +0,10 … +1,19 eV arasında değişiyor, yani sabit bir düzeltme yanıltıcı olurdu.
    μ ve α için kayma tutarlıdır ve düzeltilmiştir.
