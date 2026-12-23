"""RDKit ile bag cikarimi, valans/yuk/baglantililik denetimi (plan bolum 10, 13)."""
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdDetermineBonds

from .data import SYMBOL

RDLogger.DisableLog("rdApp.*")


def xyz_block(Z, R):
    lines = [str(len(Z)), ""]
    for z, r in zip(Z, R):
        lines.append(f"{SYMBOL.get(int(z), 'X')} {r[0]:.6f} {r[1]:.6f} {r[2]:.6f}")
    return "\n".join(lines) + "\n"


def mol_from_xyz(Z, R, charge=0):
    """XYZ -> RDKit Mol (bag cikarimi ile). Basarisizsa (None, sebep)."""
    try:
        raw = Chem.MolFromXYZBlock(xyz_block(Z, R))
        if raw is None:
            return None, "xyz_parse"
        mol = Chem.Mol(raw)
        rdDetermineBonds.DetermineBonds(mol, charge=charge)
        Chem.SanitizeMol(mol)
        return mol, "ok"
    except Exception as e:                                   # noqa: BLE001
        return None, type(e).__name__


# Notr molekullerde azami baglanti sayisi (hidrojen dahil komsu sayisi).
MAX_DEGREE = {1: 1, 6: 4, 7: 4, 8: 2, 16: 6, 17: 1}


def connectivity_check(Z, R):
    """RDKit'in mesafe/kovalent yaricap tabanli baglanti cikarimi (bag derecesi YOK).

    Bag dereceleri cozulemese bile bir yapinin baglantili ve valans olarak
    makul olup olmadigini soyler. Esikler RDKit'in kendi kovalent yaricap
    tablosundan gelir; elle sabit girilmez.
    """
    out = {"connected": False, "valence_ok": False, "n_frags": 0, "reason": ""}
    try:
        raw = Chem.MolFromXYZBlock(xyz_block(Z, R))
        if raw is None:
            out["reason"] = "xyz_parse"; return out, None
        mol = Chem.Mol(raw)
        rdDetermineBonds.DetermineConnectivity(mol)
    except Exception as e:                                   # noqa: BLE001
        out["reason"] = f"conn:{type(e).__name__}"; return out, None
    frags = Chem.GetMolFrags(mol)
    out["n_frags"] = len(frags)
    out["connected"] = len(frags) == 1
    deg_ok = all(a.GetDegree() <= MAX_DEGREE.get(a.GetAtomicNum(), 8)
                 and a.GetDegree() >= 1 for a in mol.GetAtoms())
    out["valence_ok"] = deg_ok
    if not out["connected"]:
        out["reason"] = "disconnected"
    elif not deg_ok:
        out["reason"] = "valence"
    else:
        out["reason"] = "ok"
    return out, mol


def validate(Z, R, charge=0):
    """Iki kademeli kimyasal denetim.

    valid_conn  : mesafe tabanli baglanti grafigi tek parca ve valanslar makul.
    valid       : ayrica bag dereceleri cozulup RDKit sanitize'dan geciyor
                  (kanonik SMILES uretilebiliyor) -> benzersizlik/yenilik icin.
    """
    Z = np.asarray(Z); R = np.asarray(R)
    res = {"valid": False, "valid_conn": False, "reason": "", "smiles": None,
           "n_frags": 0}
    if len(Z) < 2:
        res["reason"] = "too_small"; return res
    conn, _ = connectivity_check(Z, R)
    res["n_frags"] = conn["n_frags"]
    res["valid_conn"] = bool(conn["connected"] and conn["valence_ok"])
    if not res["valid_conn"]:
        res["reason"] = conn["reason"]; return res
    mol, why = mol_from_xyz(Z, R, charge)
    if mol is None:
        res["reason"] = f"bondorder:{why}"; return res
    if len(Chem.GetMolFrags(mol)) != 1:
        res["reason"] = "disconnected"; return res
    if any(a.GetFormalCharge() != 0 for a in mol.GetAtoms()):
        res["reason"] = "charged"; return res
    try:
        smi = Chem.MolToSmiles(Chem.RemoveHs(mol))
    except Exception:                                        # noqa: BLE001
        res["reason"] = "smiles"; return res
    res.update(valid=True, reason="ok", smiles=smi)
    return res


def geometry_report(Z, R, dmin_table, z2idx):
    """Cakisma ve asiri bozulma gostergeleri."""
    R = np.asarray(R); Z = np.asarray(Z)
    d = np.linalg.norm(R[:, None] - R[None, :], axis=-1)
    np.fill_diagonal(d, np.inf)
    ti = np.array([z2idx.get(int(z), 0) for z in Z])
    lim = dmin_table[ti[:, None], ti[None, :]]
    clash = float(np.clip(lim - d, 0, None).max())
    return {"min_dist": float(d.min()), "max_clash": clash,
            "radius": float(np.linalg.norm(R - R.mean(0), axis=1).max())}


def canonical_set(Z_list, R_list, charge=0):
    out = set()
    for Z, R in zip(Z_list, R_list):
        v = validate(Z, R, charge)
        if v["valid"]:
            out.add(v["smiles"])
    return out
