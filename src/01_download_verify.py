"""01_download_verify.py — QM7-X (Zenodo 4288677) indirme, MD5 dogrulama, acma, manifest.

Plan bolum 3. Tum arsiv 9.6 GB oldugundan pilot icin alt kume indirilir.
Kullanim:  python 01_download_verify.py --files 8000.xz 1000.xz --out data/raw
"""
import argparse, hashlib, json, lzma, os, shutil, sys, time, urllib.request

API = "https://zenodo.org/api/records/4288677"
AUX = ["README.txt", "DupMols.dat", "createDB.py"]


def md5sum(path, chunk=1 << 22):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(chunk), b""):
            h.update(b)
    return h.hexdigest()


def fetch(url, dest):
    tmp = dest + ".part"
    t0 = time.time()
    with urllib.request.urlopen(url) as r, open(tmp, "wb") as f:
        total = int(r.headers.get("Content-Length", 0))
        done = 0
        while True:
            b = r.read(1 << 20)
            if not b:
                break
            f.write(b)
            done += len(b)
            if total and done % (1 << 26) < (1 << 20):
                print(f"  {dest}: {done/1e6:7.0f}/{total/1e6:.0f} MB "
                      f"({done/1e6/max(time.time()-t0,1e-9):.1f} MB/s)", flush=True)
    os.replace(tmp, dest)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--files", nargs="+", default=["8000.xz"])
    ap.add_argument("--out", default="data/raw")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    with urllib.request.urlopen(API) as r:
        rec = json.load(r)
    meta = {f["key"]: f for f in rec["files"]}

    manifest = []
    for key in list(args.files) + AUX:
        if key not in meta:
            print(f"[skip] {key} kayitta yok"); continue
        dest = os.path.join(args.out, key)
        exp = meta[key]["checksum"].split(":")[1]
        if not os.path.exists(dest):
            print(f"[get ] {key} ({meta[key]['size']/1e6:.1f} MB)", flush=True)
            fetch(meta[key]["links"]["self"], dest)
        got = md5sum(dest)
        ok = got == exp
        print(f"[md5 ] {key}: {'OK' if ok else 'FAIL'}")
        if not ok:
            sys.exit(f"MD5 uyusmadi: {key}")
        entry = {"file": key, "size": os.path.getsize(dest), "md5": got}
        if key.endswith(".xz"):
            h5 = dest[:-3] + ".hdf5"
            if not os.path.exists(h5):
                print(f"[xz  ] aciliyor -> {h5}", flush=True)
                with lzma.open(dest) as fi, open(h5 + ".part", "wb") as fo:
                    shutil.copyfileobj(fi, fo, 1 << 22)
                os.replace(h5 + ".part", h5)
            entry["hdf5"] = os.path.basename(h5)
            entry["hdf5_size"] = os.path.getsize(h5)
        manifest.append(entry)

    with open(os.path.join(args.out, "manifest.json"), "w") as f:
        json.dump({"record": API, "files": manifest}, f, indent=2)
    print("manifest yazildi:", os.path.join(args.out, "manifest.json"))


if __name__ == "__main__":
    main()
