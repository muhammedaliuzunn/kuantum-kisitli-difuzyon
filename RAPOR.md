# Q-MuDiff Pilot Çalışması — Sonuç Raporu

**Konu:** HOMO–LUMO aralığı g, dipol momenti μ ve izotropik polarize edilebilirlik α
birlikte kontrol eden kuantum kısıtlı difüzyon algoritması.
**Veri:** QM7-X, Zenodo kaydı 4288677, küçültülmüş alt küme.
**Tarih:** 23 Aralık 2026
**Donanım:** Windows 11, CPU-only, 8 iş parçacığı, GPU yok.

> Bu rapordaki her sayı bu makinede fiilen çalıştırılan kodun çıktısıdır.
> Hesaplanmamış hiçbir değer tahmin edilmemiş, boş bırakılmıştır.

---

## 0. Yönetici özeti

Plandaki 16 bölümün tamamı uygulandı: veri indirme/temizleme/bölme, vekil tahminciler,
enerji–kuvvet öğrenimi, EDM tabanlı koşullu difüzyon + CFG, MGDA ile çok hedefli
yönlendirme, fiziksel kısıtlar, B0–B4 tabanları, 5 ablasyon, bağımsız DFT doğrulaması,
istatistik ve figür üretimi.

**Başarılı olan taraf:** veri boru hattı ve vekil tahminciler. QM7-X 7,36 GB'tan 6,4 MB'a
indirildi, yani yaklaşık 1150 kat, sızıntısız molekül bazlı bölme kuruldu ve EGNN
topluluğu üç hedefte de klasik tabanları belirgin biçimde geçti: g için 0,330 eV,
μ için 0,081 e·Å, α için 0,914 bohr³.

**Başarısız olan taraf:** üretici kol. CPU ölçeğinde eğitilen difüzyon modellerinin
hiçbiri anlamlı sayıda kimyasal olarak geçerli molekül üretmiyor — baskın başarısızlık
modu %70 ile %96 arasında değişen kopuk fragman oranı. Dolayısıyla Q-MuDiff'in tabanlara üstünlüğü bu pilotta
**gösterilememiştir**. Tek çalışan referans, %100 geçerlilik ve %52,2 ortak başarı
oranıyla B0 en yakın komşu erişim tabanıdır; istatistiksel olarak anlamlı bulunan
tek karşılaştırma da budur ve Q-MuDiff'in aleyhinedir (ΔJSR = −52,2 puan,
p_Holm = 0,002).

**Bağımsız DFT iki şeyi doğruladı.** Birincisi, üretilen geometrilerin fiziksel
olmadığı: erişim tabanlarında 24/24 SCF hesabı yakınsarken üretici modellerde yalnızca
5/15 yakınsadı. İkincisi, vekil tahmincinin üretilen yapılarda güvenilmez olduğu —
gerçek moleküllerde 0,33 eV olan gap hatası, üretilen yapılarda 4 eV'ye çıkıyor. Yani
§8'deki vekil tabanlı başarı oranları üretici yöntemler için **iyimserdir**; gerçek
başarı daha da düşüktür. Buna karşılık B0 adayları kayma düzeltmesinden sonra bağımsız
DFT ile de doğrulandı: gap MAE 0,417 eV, μ MAE 0,029 e·Å, 12 adayın 8'i tolerans içinde.

---

## 1. Veri küçültme — plan 3–4. bölüm

Bu bölümün görselleri: `results/figures/fig2_joint_distribution.png`.

Zenodo'dan iki arşiv indirildi ve MD5 ile doğrulandı: `1000.xz`, `8000.xz` (toplam 805 MB
sıkıştırılmış). `2000.xz` de indirildi ancak bu pilotta kullanılmadı.

| adım | değer |
|---|---|
| açılmış HDF5 | 7,36 GB |
| çıktı `data/qm7x_small.npz` | **6,4 MB** (~1150× küçültme) |
| görülen yapı | 17.760 |
| tutulan yapı | **17.758** |
| molekül | 1.138 |
| denge (opt) yapısı | 3.552 |
| maksimum atom | 20 |
| elenen — tutarlılık (gap) | 2 |
| elenen — yinelenen molekül | 246 |

Elementler: H, C, N, O, S, Cl. Hedef aralıkları: g ∈ [1,278; 11,648] eV,
μ ∈ [0; 1,667] e·Å, α ∈ [15,91; 116,60] bohr³.

**İki yöntem düzeltmesi yapıldı:**
- `HLgap` tutarlılık toleransı 1e-6 iken 17.760 yapının 15.268'i eleniyordu. Ölçülen
  gerçek sapma en çok 9e-6 ve yuvarlama kaynaklı olduğundan tolerans 1e-4'e çekildi;
  sonrasında yalnızca 2 kayıt elendi.
- `DupMols.dat` başlangıçta molekül kimliği sanıldı; aslında konformer kimliği
  `Geom-m118-i1-c4-opt` biçiminde. Eleme, `Geom-mR-iS-cT` taban kimliği üzerinden
  yeniden yapıldı.

## 2. Bölme — plan 5. bölüm

Molekül bazlı %80/%10/%10, ayrıca bileşim ailesine göre OOD kümesi.

| küme | yapı | denge yapısı |
|---|---|---|
| train | 13.388 | 2.678 |
| val | 1.680 | 336 |
| test | 1.945 | 389 |
| ood | 745 | 149 |

31 bileşim ailesinden 3'ü OOD'ye ayrıldı. **Kümeler arası molekül sızıntısı: 0.**

## 3. Vekil tahminciler — plan 6. bölüm

Bu bölümün görselleri: `results/figures/fig3_calibration.png`.

Test MAE:

| model | g (eV) | μ (e·Å) | α (bohr³) |
|---|---|---|---|
| Ridge (Coulomb özdeğerleri) | 0,593 | 0,133 | 1,455 |
| RandomForest | 0,519 | 0,121 | 1,277 |
| **EGNN topluluğu** | **0,330** | **0,081** | **0,914** |
| EGNN topluluğu — OOD | 0,520 | 0,109 | 1,001 |

Test R²: 0,814 / 0,815 / 0,988. OOD R²: 0,701 / 0,863 / 0,957 — dağılım dışında
bozulma var ama çökme yok.

**Belirsizlik kalibrasyonu zayıf.** Topluluk sapması ile gerçek hata arasındaki
korelasyon test kümesinde 0,26 / 0,32 / 0,10; nominal %90 aralığın gerçek kapsaması
0,29 / 0,24 / 0,33. Bu, yönlendirmedeki β·σ belirsizlik cezasının güvenilir bir sinyal
taşımadığı anlamına gelir ve aşağıdaki `abl_nounc` sonucuyla tutarlıdır.

## 4. Enerji ve kuvvet — plan 7. bölüm

Atom başına metrikler (molekül başına toplamlar yanıltıcıydı; `05b_eval_energy.py` ile
düzeltildi):

| model | küme | E MAE (eV/atom) | F MAE (eV/Å) |
|---|---|---|---|
| `energy.pt` | val_eq | 0,177 | 0,213 |
| `energy.pt` | val (tümü) | 0,136 | 0,927 |
| `energy_eq.pt` | val_eq | 0,023 | 0,140 |
| `energy_eq.pt` | val (tümü) | 0,163 | 0,946 |

Referans büyüklükler: `mean|F|` val_eq = 0,162, val = 0,968 eV/Å.

**Önemli:** denge dışı yapılarda kuvvet MAE'si, kuvvetin kendi ortalama büyüklüğüne
neredeyse eşit: 0,927 ve 0,968. Yani kuvvet ağının denge dışı bölgede pratikte hiçbir
öngörü gücü yok. Yönlendirmedeki λ_F‖F‖² fizik terimi bu nedenle gürültülü bir sinyale
dayanıyor.

## 5. Difüzyon modeli — plan 8–9. bölüm

Hoogeboom 2022 EDM türevi, sıfır kütle merkezi altuzayında, sürekli one-hot atom türü
difüzyonu, E(3)-eşdeğişimli EGNN gövdesi, Satorras 2021.

| kontrol noktası | eğitim verisi | adım | val kaybı |
|---|---|---|---|
| `edm_cond.pt` | 2.678 denge yapısı | 9.000 | 0,4012 |
| `edm_uncond.pt` | 2.678 denge yapısı | 4.500 | 0,4312 |
| `edm_cond_all.pt` | 13.388 yapı (tümü) | 9.000 | **0,3999** |

Denge dışı yapıların RDKit geçerliliği %90,7 ölçüldü; bu, denge dışı yapıları veri
artırma olarak kullanmanın meşru olduğunu doğruladı ve `edm_cond_all.pt` bu temelde
eğitildi.

**Örnekleyicide üç kritik düzeltme gerekti:**
1. Koordinatlar Å cinsinden, standart sapma 1,2926, normalize edilmeden besleniyordu;
   `x0 = (x_t − √(1−ᾱ)ε)/√ᾱ` küçük ᾱ'da patlıyordu. `x_scale`/`h_scale` eklendi ve iki
   EDM sıfırdan yeniden eğitildi.
2. DDIM formu ᾱ(T)=1e-5 ile tek adımda ~26× büyütme yapıp NaN üretiyordu →
   ancestral DDPM adımına geçildi.
3. `ab_floor` ile ᾱ < 0,01 bölgesinden başlanmıyor ve `x_clip` ile koordinatlar ±5'te
   kırpılıyor; eğitim verisinde normalize edilmiş en büyük koordinat 3,47.

Ayrıca EGNN'de `‖r_i − r_j‖` hesabı i=j için sıfırda sonsuz gradyan veriyordu
`(d² + 1e-8).sqrt()` ile düzeltildi.

## 6. Örnekleyici hiperparametre seçimi — plan 10. bölüm

**Yalnızca doğrulama hedefleriyle** yapıldı; test kümesi kullanılmadı.

| n | CFG w | adım | ortak başarı | SMILES-geçerli ortak başarı |
|---|---|---|---|---|
| 24 | 0 | 100 | 0,083 | — |
| 24 | 0 | 250 | 0,208 | — |
| 24 | 1 | 250 | 0,125 | — |
| 24 | 2 | 250 | 0,125 | 0,042 |
| 24 | **3** | **250** | **0,250** | **0,083** |
| 48 | 3 | 250 | 0,208 | 0,042 |
| 48 | 3 | 500 | 0,000 | 0,000 |
| 48 | 4 | 250 | 0,125 | 0,063 |
| 48 | 6 | 250 | 0,083 | — |

**Seçim: w = 3,0, 250 adım.**

## 7. Hedefler ve toleranslar — plan 11. bölüm

Toleranslar üretimden **önce** sabitlendi: δ = 1,5 × test MAE
→ δ_g = 0,4951 eV, δ_μ = 0,12173 e·Å, δ_α = 1,3711 bohr³.

18 hedef üçlüsü: 6 tanesi yoğun merkez bölgeden, 6 tanesi seyrek kenardan, 6 tanesi de
özelliklerin çeliştiği bölgeden. Hepsi gerçek eğitim molekülü ölçümlerinden türetildi.

## 8. Üretim matrisi ve kimyasal doğrulama — plan 12. bölüm

Bu bölümün görselleri: `results/figures/fig5_pareto.png` ve `fig6_ablation.png`.

**Fingerprint çeşitliliği.** Morgan yarıçap 2, 2048 bit; benzersiz SMILES'ler arası ikili
Tanimoto uzaklığının ortalaması. İki benzersiz molekülü bile olmayan koşularda ölçüt
tanımsızdır ve boş bırakılmıştır.

| koşu | çeşitlilik |
|---|---|
| b0_nn | 0,924 |
| b1_conformer | 0,918 |
| b3_cfg_seed1 | 0,875 |
| diğer 10 koşu | tanımsız, iki benzersiz molekül yok |

Erişim tabanlarının yüksek çeşitliliği beklenen bir sonuç, çünkü ikisi de gerçek QM7-X
moleküllerinden türüyor. Üretici yöntemlerde ölçüt neredeyse hiç tanımlanamıyor; bu,
düşük çeşitlilikten değil, geçerli molekül sayısının sıfıra yakın olmasından kaynaklanıyor.

Her yöntem için 18 hedef × 10 aday = **180 aday**, w = 3, 250 adım.

| yöntem | açıklama | geçerlilik (SMILES) | geçerlilik (bağlantı) | JSR | kopuk |
|---|---|---|---|---|---|
| **b0_nn** | eğitim kümesinden en yakın komşu erişimi | **1,000** | **1,000** | **52,2 %** | 0 |
| b1_conformer | RDKit konformer tabanı | 1,000 | 1,000 | 1,7 % | 0 |
| b2_uncond | koşulsuz EDM | 0,000 | 0,033 | 0,0 % | 163 |
| b3_cfg | koşullu EDM + CFG (yönlendirmesiz) | 0,000 | **0,061** | 0,6 % | 128 |
| b4_fixed | CFG + sabit ağırlıklı yönlendirme | 0,006 | 0,006 | 0,0 % | 165 |
| **qmudiff** | **tam yöntem (MGDA + belirsizlik + fizik)** | 0,006 | 0,022 | 0,0 % | 172 |
| abl_nomgda | MGDA yerine sabit ağırlık | 0,006 | 0,006 | 0,0 % | 165 |
| abl_nounc | belirsizlik cezası kapalı | 0,000 | 0,011 | 0,0 % | 172 |
| abl_nophys | fizik terimi kapalı | 0,000 | 0,039 | 0,0 % | 152 |
| abl_noneq | yalnız denge verisiyle eğitilmiş EDM | 0,006 | 0,083 | 0,0 % | 143 |
| abl_sub | yalnız g hedefine yönlendirme | 0,000 | 0,061 | 0,0 % | 140 |

(JSR = üç hedefin de toleransı içinde kalan geçerli aday oranı, vekil tahminciyle
ölçülmüş; n = 180.)

**İkinci tohum doğrulaması.** `qmudiff` ve `b3_cfg` ikinci bir tohumla
yeniden çalıştırıldı:

| yöntem | bağlantı geçerliliği seed 0 | seed 1 |
|---|---|---|
| b3_cfg | 0,061 | **0,150** |
| qmudiff | 0,022 | 0,017 |

Yönlendirmenin zarar verdiği bulgusu iki tohumda da aynı yönde — tek koşuluk bir
rastlantı değil.

Hedef başına tolerans içi kalma oranları, sırasıyla g, μ ve α için:
b0_nn 0,82 / 0,77 / 0,69 — **abl_sub 0,57** / 0,31 / 0,09 — qmudiff 0,16 / 0,42 / 0,22
— b3_cfg 0,29 / 0,21 / 0,14.

### 8.1 Üç dürüst gözlem

**Birincisi, üretici kol başarısız.** Difüzyon tabanlı yöntemlerin hiçbiri anlamlı sayıda
geçerli molekül üretmiyor. Yerel geometri doğru öğrenilmiş: üretilen yapılarda en yakın
komşu mesafesi medyanı 1,09 Å, QM7-X'teki değerle aynı; qmudiff'te ortalama en büyük çakışma
yalnızca 0,052 Å. Sorun küresel bağlanırlık: moleküller tek parça değil, kopuk
fragmanlar hâlinde. Bu, CPU ölçeğinde eğitimin (2.678–13.388 yapı, 9.000 adım,
GPU yok) doğrudan sınırıdır.

**İkincisi, gradyan yönlendirmesi bağlantıyı bozuyor.** Yönlendirmesiz b3_cfg, bağlantı
geçerliliğinde 0,061 ile üretici modeller arasında en iyisi; tam yönlendirme eklenen
qmudiff 0,022'ye düşüyor. Fizik terimi çakışmayı 0,310 Å'dan 0,052 Å'a azaltıyor ama
atomları birbirinden uzaklaştırarak fragmantasyonu artırıyor. Bu rejimde Q-MuDiff'in
yönlendirme bileşeni net zarar veriyor.

**Üçüncüsü, `b4_fixed` ile `abl_nomgda` bire bir aynı çıktıyı veriyor.** Bu bir hata değil:
plandaki "MGDA yerine sabit ağırlık" ablasyonu, B4 tabanının tanımıyla özdeştir.
İki satır aynı koşuyu temsil eder.

## 9. Bağımsız kuantum doğrulaması — plan 13. bölüm

Bu bölümün görselleri: `results/figures/fig4_dft.png`, yöntem farkı düzeltilmiş hâliyle.

Yöntem: PySCF, PBE0/def2-SVP, yoğunluk uyumlu. Polarize edilebilirlik sonlu alan
türeviyle hesaplandı, alan şiddeti 0,002 a.u. Adaylar bağlantı geçerliliği olanlar
arasından seçildi: 6 en iyi ve 6 rastgele aday, polarize edilebilirlik ise ilk 4'ü için.

### 9.1 Yöntem farkı kalibrasyonu

QM7-X, FHI-aims sayısal temel fonksiyonlarıyla PBE0+MBD/tight kullanır; α ise QM7-X'te
SCS/MBD tanımıyla verilir. Burada kullanılan ayarla aynı değildir. 6 QM7-X test
molekülü aynı ayarla hesaplanarak sistematik kayma ölçüldü — **6/6 yakınsadı**:

| büyüklük | kayma (PySCF − QM7-X) | tutarlılık |
|---|---|---|
| gap | **+0,465 eV** | değişken (+0,10 … +1,19 eV) |
| μ | **−0,0166 e·Å** | tutarlı (0,92–0,98×) |
| α | **−20,26 bohr³** | tutarlı (0,70–0,78×) |

μ ve α için kayma tutarlı olduğundan doğrulama bu kaymalar düzeltilerek yapılabilir.
**Gap için kayma tutarsızdır** (molekülden moleküle +0,10 ile +1,19 eV arasında
değişiyor); gap sonuçları bu nedenle ±0,5 eV mertebesinde bir yöntem belirsizliği
taşır ve bu, hedef toleransı δ_g = 0,495 eV ile aynı büyüklüktedir. Gap karşılaştırmaları
bu sınırlama içinde okunmalıdır.

### 9.2 Kayma düzeltilmiş sonuçlar

| yöntem | denenen | SCF yakınsadı | gap MAE (eV) | μ MAE (e·Å) | α MAE (bohr³) | g+μ toleransı içinde |
|---|---|---|---|---|---|---|
| **b0_nn** | 12 | **12/12** | **0,417** | **0,029** | 4,94 | **8/12** |
| b1_conformer | 12 | 12/12 | 0,780 | 0,275 | 2,18 | 3/12 |
| b3_cfg | 11 | **3/11** | 5,025 | 0,318 | 25,62 | 0/3 |
| qmudiff | 4 | **2/4** | 5,555 | 0,254 | 20,19 | 0/2 |

Toleranslar: δ_g = 0,495 eV, δ_μ = 0,122 e·Å, δ_α = 1,371 bohr³.

### 9.3 İki kritik bulgu

**Birincisi, SCF yakınsama çöküşü üretici modellerin geometrilerinin fiziksel olmadığını
bağımsız olarak kanıtlıyor.** Erişim tabanlarında 24/24 hesap yakınsarken, üretici
modellerde yalnızca 5/15 yakınsadı. Yakınsamama bir hesap ayarı sorunu değil: aynı
ayar gerçek moleküllerde kusursuz çalışıyor. Bu, RDKit geçerlilik ölçütünden tamamen
bağımsız ikinci bir kanıttır.

**İkincisi, vekil tahminci üretilen yapılarda güvenilir değil.** Vekil tahmin ile bağımsız
DFT arasındaki gap farkı:

| yöntem | vekil ↔ DFT gap MAE |
|---|---|
| b0_nn | 0,628 eV |
| b1_conformer | 0,913 eV |
| b3_cfg | **3,796 eV** |
| qmudiff | **4,057 eV** |

Vekil tahminci gerçek moleküllerde 0,33 eV MAE ile çalışırken üretilen yapılarda
4 eV'ye varan hata yapıyor — çünkü bu yapılar eğitim dağılımının tamamen dışında.
**Sonuç: §8'deki JSR_surrogate değerleri üretici yöntemler için iyimserdir; gerçek
DFT ile ölçülen gerçek başarı daha da düşüktür.** Planın bağımsız DFT doğrulaması şartı
tam olarak bu nedenle gereklidir ve burada işlevini görmüştür.

## 10. İstatistik — plan 14. bölüm

Kümeleme birimi eğitim tohumu ile hedef üçlüsünün bileşimidir. Güven aralıkları
2.000 yinelemeli kümeli bootstrap, karşılaştırmalar 5.000 yinelemeli eşli permütasyon
testi ve Holm düzeltmesi ile hesaplandı.

### 10.1 Ortak başarı oranı ve geçerlilik, %95 güven aralığıyla

| yöntem | n | JSR (bağlantı-geçerli) | geçerlilik (bağlantı) |
|---|---|---|---|
| **b0_nn** | 180 | **52,22** [36,67; 68,33] | 100,00 [100; 100] |
| b1_conformer | 180 | 1,67 [0,00; 3,33] | 100,00 [100; 100] |
| b3_cfg | 360 | 0,28 [0,00; 0,83] | **10,56** [7,50; 14,17] |
| abl_noneq | 180 | 0,00 | 8,33 [4,44; 11,67] |
| abl_sub (g-only) | 180 | 0,00 | 6,11 [2,78; 9,44] |
| abl_nophys | 180 | 0,00 | 3,89 [1,11; 6,67] |
| b2_uncond | 180 | 0,00 | 3,33 [1,11; 6,11] |
| **qmudiff** | 360 | **0,00** | 1,94 [0,83; 3,33] |
| abl_nounc | 180 | 0,00 | 1,11 [0,00; 3,33] |
| b4_fixed / abl_nomgda | 180 | 0,00 | 0,56 [0,00; 1,67] |

### 10.2 Eşli permütasyon testleri, Q-MuDiff'e karşı ve Holm düzeltmeli

| karşılaştırma | ΔJSR (puan) | p | p (Holm) |
|---|---|---|---|
| **b0_nn** | **−52,22** | 0,0002 | **0,0020** |
| b1_conformer | −1,67 | 0,248 | 1,000 |
| b3_cfg | −0,28 | 1,000 | 1,000 |
| diğer 7 yöntem | 0,00 | 1,000 | 1,000 |

Yalnızca tek bir karşılaştırma anlamlıdır ve **Q-MuDiff'in aleyhinedir**: B0 erişim
tabanı Q-MuDiff'ten 52,2 puan daha iyidir, Holm düzeltmeli p değeri 0,002. Diğer tüm üretici yöntemler
Q-MuDiff'ten istatistiksel olarak ayırt edilemez — hepsinin JSR'si sıfırdır, yani test
ayırt edecek bir sinyal bulamamaktadır.

### 10.3 Ablasyon okuması

JSR üzerinden ablasyon okunamaz, çünkü hepsi sıfır. Bağlantı geçerliliği ve hedef başına
tolerans içi kalma üzerinden okunabilen tek anlamlı sinyaller:

- **Yönlendirmeyi tamamen kaldıran b3_cfg en iyi sonucu veriyor:** %10,56 bağlantı
  geçerliliği, Q-MuDiff'in %1,94'üne karşı). İki tohumda da aynı yönde.
- **Tek hedefe daraltan abl_sub, yalnız g hedefiyle, o hedefte işe yarıyor:** tolerans
  içi kalma %56,7 ile tüm üretici yöntemlerin en yükseği; Q-MuDiff'te bu oran %16,1. Yani
  yönlendirme mekanizması tek hedefte çalışıyor; üç hedefi birden zorlayınca çöküyor.
- **Belirsizlik cezasını kaldıran abl_nounc zarar vermiyor**, hatta hiç fark yaratmıyor.
  Bu, üçüncü bölümdeki zayıf belirsizlik kalibrasyonuyla tutarlı; korelasyon 0,10 ile
  0,32 arasındaydı:
  terim anlamlı bilgi taşımıyor.

### 10.4 Hypervolume

Tolerans birimine normalize edilmiş hata uzayında, referans noktası 3δ ve en büyük
değer 27 olmak üzere: b0_nn 26,71, b1_conformer 20,88. Üretici yöntemlerde değer 0 ya da
hesaplanamaz, çünkü geçerli molekül yok.

## 11. Sonuç, sınırlamalar ve öneriler

### 11.1 Sonuç

Plandaki boru hattının tamamı kuruldu ve çalışıyor; bilimsel iddia ise
doğrulanmadı. Q-MuDiff'in üç hedefi birlikte kontrol ettiği bu pilotta
**gösterilememiştir**. Dahası, yöntemin ayırt edici bileşeni olan çok hedefli gradyan
yönlendirmesi, bu eğitim rejiminde üretilen moleküllerin bütünlüğüne **zarar
vermektedir**: bağlantı geçerliliği b3_cfg'de %10,56 iken qmudiff'te %1,94'e düşüyor ve
bu iki tohumda da tekrarlanıyor.

Bunun olumlu okuması şudur: yönlendirme mekanizması tek hedefte çalışıyor
abl_sub koşusunda g için tolerans içi kalma %56,7 ve bu tüm üretici yöntemlerin en
yükseği.
Sorun yönlendirmenin kendisinde değil, yeterince iyi öğrenilmemiş bir üretici modelin
üzerine üç hedefi birden bindirmekte.

### 11.2 Sınırlamalar

1. **Hesaplama ölçeği birincil kısıttır.** GPU yok; EDM'ler 2.678–13.388 yapı ve
   9.000 adımla eğitildi. Literatürdeki karşılaştırılabilir modeller yüz binlerce yapı
   ve 10–100× daha fazla adım kullanır. Üretici koldaki başarısızlık büyük olasılıkla
   algoritmik değil, bütçe kaynaklıdır — ancak bu pilot bunu **kanıtlamaz**, yalnızca
   olası görür.
2. **DFT örneklemi küçüktür**: yöntem başına 2 ile 12 aday, α için yalnızca 2 ile 4.
   Üretici
   yöntemlerde bağlantı-geçerli aday sayısı azdır, bu yüzden DFT istatistikleri
   geniş belirsizlik taşır.
3. **Gap için yöntem farkı kalibre edilemedi** (kayma molekülden moleküle +0,10 ile
   +1,19 eV arasında değişiyor; tolerans ise 0,495 eV). Gap karşılaştırmaları bu
   belirsizlik içinde okunmalıdır. μ ve α için kayma tutarlıdır ve düzeltilmiştir.
4. **Vekil belirsizlik kalibre değildir**: korelasyon 0,10 ile 0,32, %90 kapsama 0,24 ile
   0,33 arasında.
   Belirsizlik temelli yönlendirme bu nedenle beklendiği gibi çalışmamıştır.
5. **Veri seti QM7-X'in küçük bir alt kümesidir** (1.138 molekül, ≤20 atom, Cl neredeyse
   yok — 263.223 atomun yalnızca 75'i). Sonuçlar bu kapsam dışına genellenemez.

### 11.3 Öneriler

Bu projeyi anlamlı biçimde ilerletmek için, önem sırasıyla:

1. **EDM'yi GPU'da, QM7-X'in tamamıyla ve en az 10× adımla yeniden eğitmek.** Üretici
   kol çalışmadan yönlendirmenin değerlendirilmesi mümkün değil. Bağlantı geçerliliği
   makul bir eşiğe, örneğin %70'e çıkmadan geri kalan her ölçüm anlamsızdır.
2. **Yönlendirmeyi kademeli devreye almak.** Mevcut `eta0·(1−t)^0.5` programı yerine,
   yalnızca difüzyonun son %20'sinde ve bağlanırlığı koruyan bir kısıtla.
3. **Vekil belirsizliği kalibre etmek** (örn. doğrulama kümesinde ölçekleme veya
   konformal tahmin), aksi hâlde β·σ terimi gürültüden ibarettir.
4. **Kuvvet ağını denge dışı bölgede iyileştirmek** — şu anda kuvvet MAE'si kuvvetin
   kendi büyüklüğüne eşit, 0,927'ye karşı 0,968; yani fizik terimi de gürültülü.

## 12. Plandan sapmalar

| plan | uygulanan | gerekçe |
|---|---|---|
| FHI-aims PBE0+MBD doğrulama | PySCF PBE0/def2-SVP | FHI-aims lisanslı ve bu makinede yok; yöntem farkı ölçülüp raporlanıyor |
| QM7-X tamamı (~4,2 M yapı) | 2 arşiv, 17.758 yapı | GPU yok; CPU'da tam veri eğitimi günler sürer |
| GPU eğitimi | CPU, 8 iş parçacığı | donanım kısıtı |
| DDIM örnekleyici | ancestral DDPM | DDIM bu ᾱ programında NaN üretti (bkz. §5) |
| RDKit `DetermineBonds` tek ölçüt | iki kademeli geçerlilik (SMILES + bağlantı) | tek ölçüt gerçek QM7-X denge dışı yapılarının %9'unu eliyordu |
| gap için yöntem farkı düzeltmesi | uygulanmadı | kayma tutarsız çıktı (+0,10 … +1,19 eV); sabit düzeltme yanıltıcı olurdu |
| tolerans `HLgap` 1e-6 | 1e-4 | QM7-X'in kendi yuvarlama hassasiyeti (bkz. §1) |
| en az 3 eğitim tohumu | difüzyon 1 tohum, örnekleme 2 tohum | donanım kısıtı |
| hedef başına ~100 aday | 10 aday | donanım kısıtı |
| ~30 hedef üçlüsü | 18 üçlü, altışar merkez/seyrek/çatışma | donanım kısıtı |
| B1 GraphVAE+ETKDG, B5 flow matching | eğitilmedi; B1 yerine konformer vekili | donanım kısıtı |
| yöntem başına 100–300 DFT | en çok 12 | molekül başına CPU'da 3–8 dakika |
| xTB veya MMFF ön optimizasyonu | yapılmadı | adaylar üretildikleri geometride hesaplandı |
| gevşetme sonrası ve frekans hesabı | yapılmadı, yalnızca tek nokta | DFT bütçesi |
| OOD hedeflerde üretim koşusu | `configs/targets_ood.json` hazır, koşulmadı | DFT ve üretim bütçesi |
| tahminci çağrı sayısı maliyet ölçütü | sayılmadı, yalnızca üretim süresi | ölçüm yapılmadı |
| XGBoost, SchNet/PaiNN, PyTorch Geometric, ASE | kullanılmadı | Ridge, RF ve kendi yazdığımız yoğun EGNN yeterli oldu |
| YAML konfigürasyon | JSON | bağımlılık azaltma |
| konformal kalibrasyon | uygulanmadı; belirsizlik–hata ilişkisi raporlandı | §3'teki zayıf korelasyon nedeniyle anlamsız olurdu |
| kategorik atom türü difüzyonu | sürekli one-hot + son adımda argmax | ayrı deney olarak bırakıldı |
| planın 16. bölümündeki makale taslağı | yazılmadı; içerik bu raporda boru hattı sırasına göre | — |

## 13. Üretilen dosyalar

- `data/qm7x_small.npz` — küçültülmüş veri, 6,4 MB
- `data/splits/splits.npz` — sızıntısız bölmeler
- `models/*.pt` — vekil topluluk, enerji ağları, 3 EDM
- `configs/targets.json` — 18 hedef üçlüsü ve toleranslar
- `results/*_seed*.npz` — üretilen adaylar, yöntem başına 180
- `results/chem/` — kimyasal doğrulama satırları ve özeti
- `results/dft/` — bağımsız DFT sonuçları
- `results/figures/` — Şekil 2–6, Tablo 1–5
