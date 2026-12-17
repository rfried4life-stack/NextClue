"""Download disease descriptions and GeneReviews links into data/ (~250 MB). Run:
  py scripts/download_disease_info.py [--force]

  mondo.obo                  <- MONDO disease ontology (CC BY 4.0): definitions, synonyms, OMIM/Orphanet xrefs
  GRshortname_NBKid_genesymbol_dzname.txt <- GeneReviews index: gene symbol -> chapter (NBK id)

Then build data/disease_info.pkl with:  py scripts/build_disease_info.py
"""
import os
import sys
import time
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")

FILES = {
    "mondo.obo": "http://purl.obolibrary.org/obo/mondo.obo",
    "GRshortname_NBKid_genesymbol_dzname.txt":
        "https://ftp.ncbi.nlm.nih.gov/pub/GeneReviews/GRshortname_NBKid_genesymbol_dzname.txt",
}


def fetch(name, url, force=False):
    """Stream url into data/name, printing progress. Skips files we already have."""
    dest = os.path.join(DATA, name)
    if os.path.exists(dest) and not force:
        print(f"  have {name}")
        return dest
    print(f"  downloading {name} from {url}")
    req = urllib.request.Request(url, headers={"User-Agent": "twentygenes-research-script"})
    t0, done, last = time.time(), 0, 0.0
    with urllib.request.urlopen(req, timeout=60) as r, open(dest + ".part", "wb") as fh:
        total = int(r.headers.get("Content-Length") or 0)
        while True:
            block = r.read(1 << 20)
            if not block:
                break
            fh.write(block)
            done += len(block)
            if time.time() - last > 1.0:
                last = time.time()
                pct = f" / {total / 1e6:.1f} MB ({100 * done / total:.0f}%)" if total else ""
                print(f"    {done / 1e6:.1f} MB{pct}", end="\r", flush=True)
    os.replace(dest + ".part", dest)
    print(f"    {os.path.getsize(dest) / 1e6:.1f} MB in {time.time() - t0:.0f} s          ")
    return dest


def main():
    os.makedirs(DATA, exist_ok=True)
    force = "--force" in sys.argv
    for name, url in FILES.items():
        try:
            fetch(name, url, force)
        except Exception as e:  # noqa: BLE001
            print(f"\n  FAILED {name}: {e}\n  Download it by hand from {url} into {DATA}")
            sys.exit(1)
    print("Done. Now run: py scripts/build_disease_info.py")


if __name__ == "__main__":
    main()
