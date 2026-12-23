"""Hedef uclulerinin ve toleranslarin SECIMI (plan bolum 12).

Hedefler egitim ortak dagiliminin (a) merkezinden, (b) seyrek ama DESTEKLENEN
bolgelerinden ve (c) uc hedefin catistigi sinir bolgelerinden secilir.
Bagimsiz marjinallerin rastgele birlestirilmesiyle fiziksel olarak olanaksiz
hedef uretilmez: her hedef uclusu gercek bir egitim molekulunun olcumudur.
"""
import numpy as np

REGIONS = ("center", "sparse", "conflict")


def build_targets(y_train, n=30, seed=0, k_density=25):
    """y_train: (M,3) egitim hedefleri (fiziksel birim). -> (targets, labels)"""
    rng = np.random.default_rng(seed)
    z = (y_train - y_train.mean(0)) / (y_train.std(0) + 1e-9)
    # yogunluk: k-NN mesafesi (buyuk = seyrek)
    sub = rng.choice(len(z), size=min(4000, len(z)), replace=False)
    zs = z[sub]
    d = np.linalg.norm(zs[:, None] - zs[None, :], axis=-1)
    knn = np.sort(d, 1)[:, 1:k_density + 1].mean(1)
    r = np.linalg.norm(zs, axis=1)
    # catisma: gap buyuk + polarizebilirlik buyuk (fiziksel olarak zit egilim),
    # veya dipol buyuk + gap buyuk -> normalize uzayda zit isaretli uc bolgeler
    conflict = zs[:, 0] + zs[:, 2]               # g ve alpha es anda yuksek/dusuk
    conflict = np.abs(zs[:, 0] - zs[:, 2]) * -1 + (zs[:, 0] + zs[:, 2])
    picks, labels = [], []
    per = [n // 3, n // 3, n - 2 * (n // 3)]
    order_center = np.argsort(r)[:200]
    order_sparse = np.argsort(-knn)[:200]
    order_conf = np.argsort(-conflict)[:200]
    for lab, order, k in zip(REGIONS, (order_center, order_sparse, order_conf), per):
        sel = rng.choice(order, size=k, replace=False)
        picks.append(y_train[sub][sel]); labels += [lab] * k
    return np.concatenate(picks).astype(np.float32), np.array(labels)


def deltas_from_mae(mae, factor=1.5, floor=None):
    """Tolerans = factor x tahminci test MAE (testten ONCE sabitlenir)."""
    d = np.asarray(mae, float) * factor
    if floor is not None:
        d = np.maximum(d, floor)
    return d
