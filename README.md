# Q-MuDiff — Kuantum Kısıtlı Çok Hedefli Molekül Difüzyonu

HOMO–LUMO enerji farkını, dipol momentini ve polarize edilebilirliği aynı anda kontrol
eden bir difüzyon algoritmasının QM7-X veri seti üzerindeki pilot uygulaması.

| Proje ekibi | Numara |
|---|---|
| Muhammed Ali UZUN | 2520220010 |
| Bahar DİREK | 2520220007 |

---

## Proje ne yapmaya çalışıyor

Yeni molekül tasarlarken genelde tek bir özellik hedeflenir. Burada üç elektronik
özelliği birden sipariş ediyoruz: "HOMO–LUMO aralığı 6,5 eV, dipol momenti 0,4 e·Å,
polarize edilebilirliği 79 bohr³ olan bir molekül üret."

```mermaid
flowchart LR
    A["Hedef<br/>g = 6,5 eV<br/>mu = 0,4 e·Å<br/>alpha = 79 bohr³"] --> B["Difüzyon modeli<br/>gürültüden molekül"]
    B --> C["Çok hedefli<br/>yönlendirme<br/>MGDA"]
    C --> B
    B --> D["Aday molekül<br/>3B koordinat + atom türü"]
    D --> E["Kimya denetimi<br/>RDKit"]
    E --> F["Bağımsız doğrulama<br/>DFT"]
    F --> G["Hedefe ulaşıldı mı"]
```

Hedeflenen üç büyüklük şunlar:

| Simge | Özellik | Birim | Ne anlama geliyor |
|---|---|---|---|
| `g` | HOMO–LUMO enerji farkı | eV | Elektronik kararlılık, renk, iletkenlik |
| `mu` | Dipol momenti | e·Å | Kutupluluk, çözünürlük |
| `alpha` | İzotropik polarize edilebilirlik | bohr³ | Elektrik alana tepki |

İşin zor tarafı şu: bu üç hedef birbiriyle çelişebilir, biri iyileşirken diğeri bozulur.
Bunu çözmek için her difüzyon adımında üç hedefin gradyanları MGDA ile çakışmayacak
biçimde ağırlıklandırılıyor. Ayrıca tahmin belirsizliği ve fiziksel makullük, yani atom
çakışması ile kuvvet büyüklüğü, birer ceza terimi olarak ekleniyor.

---

## Sonuç: yöntem bu ölçekte çalışmadı

Bunu en başta söylemek gerekiyor, çünkü çalışmanın asıl bulgusu bu.

Veri boru hattı ve özellik tahmincileri beklendiği gibi çalıştı. EGNN topluluğu test
kümesinde 0,330 eV, 0,081 e·Å ve 0,914 bohr³ ortalama mutlak hataya ulaştı ve klasik
yöntemleri açık farkla geçti.

Üretici kol ise çalışmadı. Difüzyon modellerinin hiçbiri anlamlı sayıda geçerli molekül
üretmedi; adayların %70 ile %96'sı kopuk fragmanlar hâlinde çıktı. İstatistiksel olarak
anlamlı bulunan tek karşılaştırma, eğitim kümesinden en yakın molekülü getiren basit B0
tabanının yöntemi 52,2 puan geçmesi oldu; Holm düzeltmeli p değeri 0,002.

Nedeni büyük olasılıkla algoritmik değil, hesaplama bütçesi. Bu makinede GPU yok, model
13 bin yapı ve 9 bin adımla eğitilebildi. Benzer modeller normalde yüz binlerce yapı ve
10 ila 100 kat fazla adım kullanır. Bu pilot bunu kanıtlamıyor, yalnızca en olası açıklama
olarak işaret ediyor.

Ayrıntılı gerekçeler, sınırlamalar ve öneriler için [`RAPOR.md`](RAPOR.md) dosyasına bakın.

---

## Nasıl kullanılır

Ne yapmak istediğinize göre üç yol var. Çoğu kişi için birincisi yeterlidir.

### Yol 1 — Sonuçlara bakmak

Kurulum gerekmez, hiçbir şey çalıştırmanıza gerek yok. Doğrudan depodan okuyun:

| İstediğiniz | Nereye bakın |
|---|---|
| Tam rapor | [`RAPOR.md`](RAPOR.md) |
| Hazır tablolar | [`results/figures/tables.md`](results/figures/tables.md) |
| Grafikler | [`results/figures/`](results/figures/) |
| Ham sayılar, Excel'de açılır | [`results/csv/`](results/csv/) — 30 dosya, [indeksi burada](results/csv/README.md) |

### Yol 2 — Analizleri kendi makinenizde tekrarlamak

Depodaki küçültülmüş veri ve eğitilmiş modeller bunun için yeterli. 17 GB'lık ham veriyi
indirmenize gerek yok.

Önce bağımlılıklar. Birebir aynı sürümler için:

```powershell
pip install -r requirements.txt
```

Sonra sırayla:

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

Bu dört komut `results/` altındaki her şeyi sıfırdan yeniden üretir. Ölçülen toplam süre
8 iş parçacıklı bir CPU'da yaklaşık 30 saniye. İki ayrı koşuda test edildi: üretilen
dosyaların tamamı, figür PNG'leri dahil, depodakilerle bit düzeyinde aynı çıktı.

### Yol 3 — Her şeyi sıfırdan kurmak

Ham veri indirmesi dahil tüm zinciri çalıştırır:

```powershell
bash run_all.sh
```

Bu komut Zenodo'dan yaklaşık 805 MB indirir, diskte 17 GB yer açar ve GPU'suz bir
makinede 6 ila 7 saat sürer.

---

## Boru hattı

Her modül bir öncekinin çıktısını kullanır. Numaralar araştırma planındaki bölüm
numaralarıyla eşleşir.

```mermaid
flowchart TD
    subgraph A["Aşama A — Veri"]
        A1["01 indir + MD5"] --> A2["02 küçült<br/>7,36 GB → 6,4 MB"]
        A2 --> A3["03 böl<br/>%80/%10/%10 + OOD"]
    end
    subgraph B["Aşama B — Tahminciler"]
        B1["04 vekil tahminci<br/>Ridge, RF, EGNN"]
        B2["05 enerji + kuvvet"]
    end
    subgraph C["Aşama C — Difüzyon"]
        C1["06 EDM eğitimi<br/>koşullu + koşulsuz"]
        C2["06b hedefler<br/>18 üçlü + tolerans"]
        C3["06c örnekleyici taraması"]
    end
    subgraph D["Aşama D — Üretim"]
        D1["07 Q-MuDiff<br/>+ tabanlar + 5 ablasyon"]
        D2["08 erişim tabanları"]
    end
    subgraph E["Aşama E — Doğrulama"]
        E1["09 kimya denetimi"] --> E2["10 bağımsız DFT"]
        E2 --> E3["11 istatistik"]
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

| Dosya | İşlev | Süre |
|---|---|---|
| [`src/01_download_verify.py`](src/01_download_verify.py) | Zenodo indirme, MD5 doğrulama, XZ açma | ~1 saat, ağa bağlı |
| [`src/02_prepare_qm7x.py`](src/02_prepare_qm7x.py) | HDF5'ten `.npz`'ye, tutarlılık denetimi, küçültme | ~20 dk |
| [`src/03_split_groups.py`](src/03_split_groups.py) | Molekül bazlı bölme ve OOD ailesi | saniyeler |
| [`src/04_train_surrogates.py`](src/04_train_surrogates.py) | Ridge, RF ve çok görevli EGNN topluluğu | ~35 dk |
| [`src/05_train_energy_force.py`](src/05_train_energy_force.py) | Enerji ve konservatif kuvvet | ~40 dk |
| [`src/05b_eval_energy.py`](src/05b_eval_energy.py) | Enerji ağlarının atom başına değerlendirmesi | saniyeler |
| [`src/06_train_edm.py`](src/06_train_edm.py) | E(3)-eşdeğişimli difüzyon, CFG | model başına ~30 dk |
| [`src/06b_make_targets.py`](src/06b_make_targets.py) | 18 hedef üçlüsü ve toleranslar | saniyeler |
| [`src/06c_sweep_sampler.py`](src/06c_sweep_sampler.py) | CFG ağırlığı ve adım taraması | ~25 dk |
| [`src/07_qmudiff.py`](src/07_qmudiff.py) | Q-MuDiff örnekleme, tabanlar, ablasyonlar | **133 dk**, 11 koşu |
| [`src/08_generate_baselines.py`](src/08_generate_baselines.py) | En yakın komşu ve konformer tabanları | saniyeler |
| [`src/09_validate_chemistry.py`](src/09_validate_chemistry.py) | RDKit valans, bağlantı ve yük denetimi | **22 sn** |
| [`src/10_run_dft.py`](src/10_run_dft.py) | Bağımsız DFT doğrulaması | **23 dk**, 45 hesap |
| [`src/11_statistics.py`](src/11_statistics.py) | Bootstrap, permütasyon, Holm, hypervolume | **4 sn** |
| [`src/12_figures_tables.py`](src/12_figures_tables.py) | Şekiller ve tablolar | **4 sn** |
| [`src/13_export_csv.py`](src/13_export_csv.py) | 30 CSV dosyası | **2 sn** |
| [`src/qmudiff/`](src/qmudiff/) | Çekirdek kütüphane: EGNN, difüzyon, MGDA, kimya | — |

İki kabuk betiği var. [`run_all.sh`](run_all.sh) yukarıdaki zincirin tamamını baştan
sona çalıştırır. [`gen_all.sh`](gen_all.sh) yalnızca D aşamasındaki 11 üretim koşusunu
çalıştırır; modeller zaten eğitilmişken üretimi tekrarlamak için kullanılır.

Koyu yazılan süreler doğrudan ölçüldü. Diğerleri dosya zaman damgalarından çıkarılan
yaklaşık değerlerdir. Hepsi 8 iş parçacıklı bir CPU içindir.

---

## Sonuçlar

### Veri setinin dağılımı

Gri noktalar eğitim kümesi, kırmızı noktalar dağılım dışı bileşim ailesi, mavi yıldızlar
seçilen 18 hedef üçlüsü. Hedefler bilerek üç farklı bölgeden seçildi: yoğun merkez,
seyrek kenar ve özelliklerin birbiriyle çeliştiği bölgeler.

![Şekil 2 — hedeflerin birlikte dağılımı](results/figures/fig2_joint_distribution.png)

### Tahminci doğruluğu

Üst sırada tahmin ile gerçek değer karşılaştırması, alt sırada belirsizlik kalibrasyonu.
İdeal durumda artan σ ile artan hata beklenir, ama ilişki zayıf çıktı; korelasyon 0,10 ile
0,32 arasında. Bu, belirsizlik temelli yönlendirmenin neden işe yaramadığını açıklıyor.

![Şekil 3 — tahminci doğruluğu ve belirsizlik](results/figures/fig3_calibration.png)

### Bağımsız DFT doğrulaması

Mavi ve turuncu noktalar erişim tabanlarına ait ve köşegene yakın duruyor. Yeşil ve
kırmızı noktalar üretici modellerin adayları; hedef ne olursa olsun 2 eV civarında
kümelenmişler, yani hedefi hiç tutmuyorlar.

![Şekil 4 — bağımsız DFT karşılaştırması](results/figures/fig4_dft.png)

### Yöntem karşılaştırması

Solda ortak başarı oranı ve %95 kümeli bootstrap güven aralığı, sağda kimyasal geçerlilik.
Yalnızca iki erişim tabanı görünür yükseklikte; dokuz üretici yöntemin tamamı sıfıra yakın.

![Şekil 6 — yöntem ve ablasyon karşılaştırması](results/figures/fig6_ablation.png)

Şekildeki geçerlilik SMILES düzeyindedir, yani bağ dereceleri çözülüp RDKit doğrulamasından
geçen moleküller. Aşağıdaki tablo ise daha gevşek olan bağlantı düzeyini kullanır: yapının
tek parça olması ve valansların makul olması yeterli. İkisi farklı ölçüt olduğu için
sayılar birbirini tutmaz.

| Yöntem | Geçerlilik, bağlantı | JSR | Açıklama |
|---|---|---|---|
| **b0_nn** | %100 | **%52,2** | Eğitim kümesinden en yakın komşu erişimi |
| b1_conformer | %100 | %1,7 | RDKit konformer tabanı |
| b3_cfg | %10,6 | %0,3 | Koşullu difüzyon, yönlendirmesiz |
| **qmudiff** | %1,9 | %0,0 | Tam yöntem |

JSR, üç hedefin de toleransı içinde kalan geçerli aday oranıdır. Tam tablo
[`results/csv/12_istatistik_ozeti.csv`](results/csv/12_istatistik_ozeti.csv) dosyasında.

Buradaki en dikkat çekici bulgu şu: yönlendirme eklemek sonucu kötüleştiriyor. Yönlendirmesiz
b3_cfg %10,6 geçerlilikle üretici modellerin en iyisi, tam yöntem ise %1,9'a düşüyor. Bu iki
ayrı tohumda da tekrarlandı. Buna karşılık tek hedefe daraltılan ablasyon, yalnızca g'yi
hedefleyen koşu, o hedefte %56,7 ile tüm üretici yöntemleri geçiyor. Yani mekanizma tek
hedefte çalışıyor, üç hedefi birden bindirince çöküyor.

---

## Veri küçültme

Zenodo arşivinin tamamı sıkıştırılmış hâlde yaklaşık 9,6 GB. Pilotta `1000.xz` ve `8000.xz`
indirildi, MD5 ile doğrulandı; açılmış HDF5 7,36 GB tuttu.

```mermaid
flowchart LR
    A["Zenodo arşivi<br/>805 MB sıkıştırılmış"] --> B["Açılmış HDF5<br/>7,36 GB"]
    B --> C["42 özellikten<br/>yalnız 10 alan"]
    C --> D["1 denge + 4 denge dışı<br/>yapı / molekül"]
    D --> E["float32 / int8<br/>merkez çıkarılmış"]
    E --> F["Tutarlılık denetimi<br/>+ tekrar eleme"]
    F --> G["qm7x_small.npz<br/>6,4 MB"]
```

Sonuçta 7,36 GB, 6,4 MB'a indi; yaklaşık 1150 kat küçülme. Elde 17 758 yapı, 1 138 molekül
ve 3 552 denge yapısı kaldı. Denetim raporu
[`data/qm7x_small_report.json`](data/qm7x_small_report.json) dosyasında.

Uygulanan çapraz denetimler: `HLgap ↔ eL−eH`, `DIP ↔ ‖vDIP‖`, `mPOL ↔ tr(mTPOL)/3`.

Ham veri bu depoda yok. `data/raw/` yaklaşık 17 GB tutuyor ve `.gitignore` ile dışarıda
bırakıldı. Gerekirse `python src/01_download_verify.py` ile yeniden indirilir. Depodaki
`data/qm7x_small.npz` tüm analizleri tekrarlamaya yeter.

---

## Depo yapısı

| Klasör | İçerik |
|---|---|
| [`src/`](src/) | Analiz modülleri 01–13 |
| [`src/qmudiff/`](src/qmudiff/) | Çekirdek kütüphane |
| [`results/`](results/) | Üretilen adaylar, kimya denetimi, DFT, istatistik |
| [`results/csv/`](results/csv/) | 30 CSV dosyası, [indeksi burada](results/csv/README.md) |
| [`results/figures/`](results/figures/) | Şekiller ve `tables.md` |
| [`configs/`](configs/) | Hedef üçlüleri ve toleranslar |
| [`data/`](data/) | Küçültülmüş veri seti ve bölmeler |
| [`models/`](models/) | Eğitilmiş modeller |
| [`requirements.txt`](requirements.txt) | Çalışma ortamının birebir paket sürümleri |
| [`RAPOR.md`](RAPOR.md) | Tam sonuç raporu |

---

## Plandan sapmalar

Donanım kısıtı belirleyici oldu: CPU, 8 iş parçacığı, GPU yok. Aşağıdakiler gizlenmemesi
gereken sınırlılıklar ve sonuç dosyalarında da belirtiliyor.

1. **Ölçek.** Plan 4,2 milyon yapıya ölçeklemeyi öngörür; burada yalnızca pilot alt küme
   eğitildi.
2. **Tohum sayısı.** Plan en az 3 eğitim tohumu ister. Difüzyon tek tohumla eğitildi,
   örnekleme 2 tohumla yapıldı.
3. **Aday sayısı.** Hedef başına 100 yerine 10 aday üretildi.
4. **Eksik tabanlar.** GraphVAE+ETKDG ve flow matching tabanları eğitilmedi. Birincisinin
   yerine konformer tabanlı ucuz bir vekil raporlanıyor.
5. **DFT yöntemi.** FHI-aims PBE0+MBD/tight yerine PySCF PBE0/def2-SVP kullanıldı. Yöntem
   farkı QM7-X test molekülleri üzerinde ölçüldü. Polarize edilebilirlik QM7-X'te SCS/MBD
   tanımlıdır, burada sonlu alan DFT türevidir; ikisi özdeş kabul edilmiyor.
6. **Geometri gevşetmesi ve frekans analizi** yapılmadı, yalnızca tek nokta hesabı.
7. **Atom türü difüzyonu.** Kategorik difüzyon ayrı bir deney olarak bırakıldı; sürekli
   one-hot yaklaşımı kullanıldı ve son adımda argmax ile ayrıklaştırıldı.
8. **Konformal kalibrasyon** uygulanmadı; bunun yerine belirsizlik ile hata ilişkisi
   raporlandı.
9. **Örnekleyici.** DDIM yerine ancestral DDPM kullanıldı, çünkü DDIM bu ᾱ programında
   sayısal olarak ıraksadı. Ayrıntı [`RAPOR.md`](RAPOR.md) beşinci bölümde.
10. **Gap düzeltmesi.** Yöntem farkı düzeltmesi gap için uygulanamadı; kayma molekülden
    moleküle +0,10 ile +1,19 eV arasında değişiyor. μ ve α için kayma tutarlı çıktı ve
    düzeltildi.

---

## Kaynaklar

- Veri: [QM7-X, Zenodo 4288677](https://zenodo.org/records/4288677)
- Hoogeboom ve ark., *Equivariant Diffusion for Molecule Generation in 3D*, 2022
- Satorras ve ark., *E(n) Equivariant Graph Neural Networks*, 2021
- Sener & Koltun, *Multi-Task Learning as Multi-Objective Optimization*, 2018
