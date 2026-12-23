# Q-MuDiff — Kuantum Kısıtlı Çok Hedefli Molekül Difüzyonu

**HOMO–LUMO enerji farkı, dipol momenti ve polarize edilebilirliği _aynı anda_ kontrol
eden bir difüzyon algoritmasının QM7-X veri seti üzerinde pilot uygulaması.**

| Proje ekibi | Numara |
|---|---|
| Muhammed Ali UZUN | 2520220010 |
| Bahar DİREK | 2520220007 |

---

## Proje ne yapmaya çalışıyor?

Normalde yeni molekül tasarlarken tek bir özelliği hedeflersiniz. Bu projede **üç
elektronik özelliği birden** sipariş ediyoruz: "bana HOMO–LUMO aralığı 6,5 eV, dipol
momenti 0,4 e·Å, polarize edilebilirliği 79 bohr³ olan bir molekül üret."

```mermaid
flowchart LR
    A["Hedef<br/>g = 6,5 eV<br/>mu = 0,4 e·Å<br/>alpha = 79 bohr³"] --> B["Difüzyon modeli<br/>gürültüden molekül"]
    B --> C["Çok hedefli<br/>yönlendirme<br/>(MGDA)"]
    C --> B
    B --> D["Aday molekül<br/>3B koordinat + atom türü"]
    D --> E["Kimya denetimi<br/>RDKit"]
    E --> F["Bağımsız doğrulama<br/>DFT (PySCF)"]
    F --> G["Hedefe ulaşıldı mı?"]
```

**Üç hedef:**

| Simge | Özellik | Birim | Ne işe yarar |
|---|---|---|---|
| `g` | HOMO–LUMO enerji farkı | eV | Molekülün elektronik kararlılığı, renk, iletkenlik |
| `mu` | Dipol momenti | e·Å | Kutupluluk, çözünürlük |
| `alpha` | İzotropik polarize edilebilirlik | bohr³ | Elektrik alana tepki, moleküller arası kuvvetler |

**Yöntemin ayırt edici yanı:** üç hedef birbiriyle çelişebilir (biri iyileşirken diğeri
bozulur). Bunu çözmek için **MGDA** (çok hedefli gradyan inişi) ile her adımda üç hedefin
gradyanlarını çakışmayacak şekilde ağırlıklandırıyoruz; ayrıca tahmin belirsizliği ve
fiziksel makullük (atom çakışması, kuvvet büyüklüğü) ceza terimi olarak ekleniyor.

---

## ⚠️ Dürüst sonuç: yöntem bu ölçekte çalışmadı

Bunu en başta belirtmek gerekiyor, çünkü deponun asıl bulgusu budur.

| | Sonuç |
|---|---|
| ✅ **Çalışan** | Veri boru hattı, vekil tahminciler (EGNN topluluğu test MAE **0,330 eV / 0,081 e·Å / 0,914 bohr³**) |
| ❌ **Çalışmayan** | Üretici kol — difüzyon modelleri anlamlı sayıda geçerli molekül üretmiyor (**%70–96 kopuk fragman**) |
| 📊 **İstatistik** | Anlamlı tek karşılaştırma, basit B0 tabanının yöntemi **52,2 puan** geçmesi (p_Holm = 0,002) |
| 🔍 **Neden** | GPU yok; model 13 bin yapı ve 9 bin adımla eğitilebildi. Benzer modeller normalde yüz binlerce yapı ve 10–100× adım kullanır |

Ayrıntılı gerekçeler, sınırlamalar ve öneriler: **[`RAPOR.md`](RAPOR.md)** (13 bölüm).

---

## Nasıl kullanılır?

Ne yapmak istediğinize göre üç yol var. **Çoğu kişi için 1. yol yeterlidir.**

### Yol 1 — Sadece sonuçlara bakmak (kurulum gerekmez, 0 dakika)

Hiçbir şey çalıştırmadan, doğrudan depodan okuyun:

| İstediğiniz | Nereye bakın |
|---|---|
| Tam rapor | [`RAPOR.md`](RAPOR.md) |
| Hazır tablolar | [`results/figures/tables.md`](results/figures/tables.md) |
| Grafikler | [`results/figures/`](results/figures/) |
| Ham sayılar (Excel'de açılır) | [`results/csv/`](results/csv/) — 30 dosya, [indeksi burada](results/csv/README.md) |

### Yol 2 — Analizleri kendi makinenizde tekrarlamak (~2 dakika)

Depodaki küçültülmüş veri ve eğitilmiş modeller bunun için yeterli; **17 GB ham veriyi
indirmenize gerek yok.**

```powershell
pip install numpy scipy pandas torch scikit-learn rdkit pyscf matplotlib
```

```powershell
python src/09_validate_chemistry.py --results "results/*_seed*.npz" --out results/chem
```

```powershell
python src/11_statistics.py
```

```powershell
python src/12_figures_tables.py
```

```powershell
python src/13_export_csv.py
```

Bu dört komut `results/` altındaki her şeyi sıfırdan yeniden üretir ve depodakilerle
aynı sayıları vermelidir.

### Yol 3 — Her şeyi sıfırdan kurmak (~6–7 saat, CPU)

Ham veri indirmesi dahil tüm zinciri çalıştırır:

```powershell
bash run_all.sh
```

> **Dikkat:** bu komut Zenodo'dan ~805 MB indirir, diskte ~17 GB yer açar ve 8
> çekirdekli bir CPU'da yaklaşık 6–7 saat sürer. GPU varsa çok daha hızlıdır.

---

## Boru hattı — 14 modül

Her modül bir öncekinin çıktısını kullanır. Numaralar plandaki bölüm numaralarıyla
birebir eşleşir.

```mermaid
flowchart TD
    subgraph A["Aşama A — Veri"]
        A1["01 indir + MD5<br/>Zenodo 4288677"] --> A2["02 küçült<br/>7,36 GB → 6,4 MB"]
        A2 --> A3["03 böl<br/>%80/%10/%10 + OOD"]
    end
    subgraph B["Aşama B — Tahminciler"]
        B1["04 vekil tahminci<br/>Ridge / RF / EGNN"]
        B2["05 enerji + kuvvet<br/>F = -grad E"]
    end
    subgraph C["Aşama C — Difüzyon"]
        C1["06 EDM eğitimi<br/>koşullu + koşulsuz"]
        C2["06b hedefler<br/>18 üçlü + tolerans"]
        C3["06c örnekleyici taraması<br/>CFG w, adım sayısı"]
    end
    subgraph D["Aşama D — Üretim"]
        D1["07 Q-MuDiff<br/>+ B2-B4 + 5 ablasyon"]
        D2["08 tabanlar<br/>B0 erişim, B1 konformer"]
    end
    subgraph E["Aşama E — Doğrulama"]
        E1["09 kimya denetimi<br/>RDKit"] --> E2["10 bağımsız DFT<br/>PySCF PBE0"]
        E2 --> E3["11 istatistik<br/>bootstrap + Holm"]
        E3 --> E4["12 figür + tablo"]
        E4 --> E5["13 CSV dışa aktarım"]
    end
    A3 --> B1
    A3 --> B2
    B1 --> C1
    A3 --> C1
    B1 --> C2
    C1 --> C3
    C2 --> D1
    C3 --> D1
    B1 --> D1
    B2 --> D1
    C2 --> D2
    D1 --> E1
    D2 --> E1
```

| Dosya | İşlev | Yaklaşık süre (CPU) |
|---|---|---|
| [`src/01_download_verify.py`](src/01_download_verify.py) | Zenodo indirme, MD5, XZ açma | ~1 saat (ağa bağlı) |
| [`src/02_prepare_qm7x.py`](src/02_prepare_qm7x.py) | HDF5 → `.npz`, tutarlılık denetimleri, **küçültme** | ~20 dk |
| [`src/03_split_groups.py`](src/03_split_groups.py) | Molekül bazlı bölme + OOD ailesi | saniyeler |
| [`src/04_train_surrogates.py`](src/04_train_surrogates.py) | Ridge / RF + çok görevli EGNN topluluğu | ~35 dk |
| [`src/05_train_energy_force.py`](src/05_train_energy_force.py) | Enerji + konservatif kuvvet | ~40 dk |
| [`src/06_train_edm.py`](src/06_train_edm.py) | E(3)-eşdeğişimli difüzyon, CFG | ~30 dk × 3 model |
| [`src/06b_make_targets.py`](src/06b_make_targets.py) | 18 hedef üçlüsü + toleranslar | saniyeler |
| [`src/06c_sweep_sampler.py`](src/06c_sweep_sampler.py) | CFG ağırlığı ve adım taraması | ~25 dk |
| [`src/07_qmudiff.py`](src/07_qmudiff.py) | Q-MuDiff örnekleme + tabanlar + ablasyonlar | **133 dk** (11 koşu, ölçüldü) |
| [`src/08_generate_baselines.py`](src/08_generate_baselines.py) | B0 erişim, B1′ konformer | saniyeler |
| [`src/09_validate_chemistry.py`](src/09_validate_chemistry.py) | RDKit valans / bağlantı / yük denetimi | ~1 dk |
| [`src/10_run_dft.py`](src/10_run_dft.py) | **Bağımsız** DFT (PySCF PBE0/def2-SVP) | **23 dk** (45 hesap, ölçüldü) |
| [`src/11_statistics.py`](src/11_statistics.py) | Bootstrap, permütasyon, Holm, hypervolume | saniyeler |
| [`src/12_figures_tables.py`](src/12_figures_tables.py) | Şekil 2–6, Tablo 1–5 | saniyeler |
| [`src/13_export_csv.py`](src/13_export_csv.py) | 30 CSV dosyası | saniyeler |
| [`src/qmudiff/`](src/qmudiff/) | Çekirdek kütüphane: EGNN, difüzyon, MGDA, kimya | — |

> Süreler 8 iş parçacıklı bir CPU'da ölçülmüştür. Kalın yazılanlar doğrudan ölçüm,
> diğerleri dosya zaman damgalarından çıkarılan yaklaşık değerlerdir.

---

## Sonuçlar bir bakışta

### Veri setinin dağılımı

Üç hedefin birlikte dağılımı. Gri noktalar eğitim kümesi, kırmızı noktalar OOD
(dağılım dışı) bileşim ailesi, mavi yıldızlar seçilen 18 hedef üçlüsüdür. Hedefler
bilerek üç farklı bölgeden seçildi: yoğun merkez, seyrek kenar ve özelliklerin
çeliştiği bölgeler.

![Şekil 2 — hedeflerin birlikte dağılımı](results/figures/fig2_joint_distribution.png)

### Vekil tahminci doğruluğu

Üst sıra: tahmin ↔ gerçek. Alt sıra: belirsizlik kalibrasyonu — ideal durumda artan σ
ile artan hata beklenir, ama ilişki zayıf (korelasyon 0,10–0,32).

![Şekil 3 — tahminci doğruluğu ve belirsizlik](results/figures/fig3_calibration.png)

### Bağımsız DFT doğrulaması

Mavi ve turuncu (erişim tabanları) köşegene yakın. Yeşil ve kırmızı (üretici modeller)
hedef ne olursa olsun ~2 eV'de kümelenmiş — üretilen moleküller hedefi tutmuyor.

![Şekil 4 — bağımsız DFT karşılaştırması](results/figures/fig4_dft.png)

### Yöntem karşılaştırması

![Şekil 6 — yöntem ve ablasyon karşılaştırması](results/figures/fig6_ablation.png)

Solda ortak başarı oranı (%95 kümeli bootstrap güven aralığıyla), sağda kimyasal
geçerlilik. Yalnızca iki erişim tabanı görünür yükseklikte; dokuz üretici yöntemin
tamamı sıfıra yakındır.

> **Not:** Şekildeki geçerlilik **SMILES düzeyindedir** (bağ dereceleri çözülüp RDKit
> doğrulamasından geçen moleküller). Aşağıdaki tablo ise daha gevşek olan **bağlantı
> düzeyini** kullanır (yapı tek parça ve valanslar makul). İkisi farklı ölçütlerdir;
> bu yüzden sayılar birbirini tutmaz.

| Yöntem | Geçerlilik (bağlantı) | JSR | Açıklama |
|---|---|---|---|
| **b0_nn** | %100 | **%52,2** | Eğitim kümesinden en yakın komşu erişimi |
| b1_conformer | %100 | %1,7 | RDKit konformer tabanı |
| b3_cfg | %10,6 | %0,3 | Koşullu difüzyon, yönlendirmesiz |
| **qmudiff** | %1,9 | %0,0 | Tam yöntem (MGDA + belirsizlik + fizik) |

JSR = üç hedefin de toleransı içinde kalan geçerli aday oranı. Tam tablo:
[`results/csv/12_istatistik_ozeti.csv`](results/csv/12_istatistik_ozeti.csv)

> **Dikkat çeken bulgu:** yönlendirme eklemek sonucu **kötüleştiriyor** (b3_cfg %10,6 →
> qmudiff %1,9), ve bu iki ayrı tohumda da tekrarlanıyor. Buna karşılık tek hedefe
> daraltılan ablasyon (`abl_sub`, yalnız g) o hedefte %56,7 ile tüm üretici yöntemlerin
> en iyisi. Yani mekanizma tek hedefte çalışıyor, üç hedefi birden bindirince çöküyor.

---

## Veri küçültme

Zenodo arşivinin tamamı ~9,6 GB sıkıştırılmış. Pilotta `1000.xz` + `8000.xz` indirildi
(≈805 MB, MD5 doğrulandı), açılmış HDF5 7,36 GB.

```mermaid
flowchart LR
    A["Zenodo arşivi<br/>805 MB sıkıştırılmış"] --> B["Açılmış HDF5<br/>7,36 GB"]
    B --> C["42 özellikten<br/>yalnız 10 alan"]
    C --> D["1 denge + 4 denge dışı<br/>yapı / molekül"]
    D --> E["float32 / int8<br/>merkez çıkarılmış"]
    E --> F["Tutarlılık denetimi<br/>+ tekrar eleme"]
    F --> G["qm7x_small.npz<br/>6,4 MB"]
```

**Sonuç: 7,36 GB → 6,4 MB (~1150×)**, 17 758 yapı / 1 138 molekül / 3 552 denge yapısı.
Denetim raporu: [`data/qm7x_small_report.json`](data/qm7x_small_report.json).

Uygulanan çapraz denetimler: `HLgap ↔ eL−eH`, `DIP ↔ ‖vDIP‖`, `mPOL ↔ tr(mTPOL)/3`.

> **Ham veri bu depoda değildir.** `data/raw/` ~17 GB tutar ve `.gitignore` ile dışarıda
> bırakılmıştır. Gerekirse `python src/01_download_verify.py` ile yeniden indirilir.
> Depodaki `data/qm7x_small.npz` tüm analizleri tekrarlamaya yeter.

---

## Depo yapısı

| Klasör | İçerik |
|---|---|
| [`src/`](src/) | Analiz modülleri 01–13 |
| [`src/qmudiff/`](src/qmudiff/) | Çekirdek kütüphane |
| [`results/`](results/) | Üretilen adaylar, kimya denetimi, DFT, istatistik |
| [`results/csv/`](results/csv/) | 30 CSV dosyası ([indeks](results/csv/README.md)) |
| [`results/figures/`](results/figures/) | Şekil 2–6 ve `tables.md` |
| [`configs/`](configs/) | 18 hedef üçlüsü ve toleranslar |
| [`data/`](data/) | Küçültülmüş veri seti ve bölmeler |
| [`models/`](models/) | Eğitilmiş modeller (vekil, enerji, 3 difüzyon) |
| [`RAPOR.md`](RAPOR.md) | Tam sonuç raporu |

---

## Plandan sapmalar

Donanım kısıtı: CPU, 8 iş parçacığı, **GPU yok**. Bunlar gizlenmemesi gereken
sınırlılıklardır ve sonuç dosyalarında da belirtilir.

1. **Ölçek** — plan 4,2 M yapıya ölçeklemeyi öngörür; burada pilot alt küme eğitildi.
2. **Tohum sayısı** — plan ≥3 eğitim tohumu ister; difüzyon tek tohumla eğitildi,
   örnekleme 2 tohumla yapıldı.
3. **Aday sayısı** — hedef başına 100 yerine 10 aday.
4. **B1 (GraphVAE+ETKDG) ve B5 (flow matching)** eğitilmedi; B1 yerine konformer
   tabanlı ucuz bir vekil (B1′) raporlanır.
5. **DFT** — FHI-aims PBE0+MBD/tight yerine PySCF PBE0/def2-SVP. Yöntem farkı QM7-X
   test molekülleri üzerinde ölçülür; α QM7-X'te SCS/MBD tanımlıdır, burada sonlu alan
   DFT türevidir — **özdeş kabul edilmez**.
6. **Geometri gevşetmesi ve frekans analizi** yapılmadı (tek nokta hesabı).
7. **Kategorik atom türü difüzyonu** ayrı deney olarak bırakıldı; sürekli one-hot
   yaklaşımı kullanıldı, son adımda argmax ile ayrıklaştırıldı.
8. **Konformal kalibrasyon** uygulanmadı; belirsizlik–hata ilişkisi raporlanır.
9. **DDIM yerine ancestral DDPM** kullanıldı; DDIM bu ᾱ programında sayısal olarak
   ıraksıyordu ([`RAPOR.md`](RAPOR.md) §5).
10. **Gap için yöntem farkı düzeltmesi uygulanamadı** — kayma molekülden moleküle
    +0,10 … +1,19 eV arasında değişiyor. μ ve α için kayma tutarlıdır, düzeltilmiştir.

---

## Kaynaklar

- **Veri:** [QM7-X, Zenodo 4288677](https://zenodo.org/records/4288677)
- **EDM difüzyon:** Hoogeboom ve ark., *Equivariant Diffusion for Molecule Generation in 3D*, 2022
- **EGNN:** Satorras ve ark., *E(n) Equivariant Graph Neural Networks*, 2021
- **MGDA:** Sener & Koltun, *Multi-Task Learning as Multi-Objective Optimization*, 2018
