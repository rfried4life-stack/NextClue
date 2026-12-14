"""Variant step 1: download the public variant data (~185 MB) into data/.

  clinvar.vcf.gz               <- NCBI ClinVar, GRCh38 weekly VCF (~180 MB)
  ncbiRefSeqSelect.txt.gz      <- UCSC hg38 RefSeq Select / MANE transcripts (gene regions, ~2 MB)

Then run scripts/build_variant_db.py. Existing files are kept unless --force.
Only these two public files are fetched; no patient data ever leaves this computer.
"""
import argparse
import os
import sys
import time
import urllib.error
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")

FILES = {
    "clinvar.vcf.gz": "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz",
    "ncbiRefSeqSelect.txt.gz":
        "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/ncbiRefSeqSelect.txt.gz",
}


def fetch(name, url, force=False):
    """Download url into data/name with a progress line; skip if present (unless force)."""
    dest = os.path.join(DATA, name)
    if os.path.exists(dest) and not force:
        print(f"  have {name} ({os.path.getsize(dest) / 1e6:.1f} MB)")
        return dest
    print(f"  downloading {name} from {url}")
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (research download script)"})
    t0 = time.time()
    with urllib.request.urlopen(req, timeout=60) as r, open(dest + ".part", "wb") as fh:
        total = int(r.headers.get("Content-Length") or 0)
        done = 0
        last = 0.0
        while True:
            chunk = r.read(1 << 20)
            if not chunk:
                break
            fh.write(chunk)
            done += len(chunk)
            now = time.time()
            if now - last > 1.0:
                last = now
                pct = f"{100 * done / total:5.1f}%" if total else "     "
                rate = done / 1e6 / max(now - t0, 1e-6)
                sys.stdout.write(f"\r    {pct}  {done / 1e6:7.1f} MB  {rate:5.1f} MB/s")
                sys.stdout.flush()
    os.replace(dest + ".part", dest)
    print(f"\r    {os.path.getsize(dest) / 1e6:.1f} MB in {time.time() - t0:.0f}s" + " " * 20)
    return dest


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true", help="download again even if the file exists")
    args = ap.parse_args()
    os.makedirs(DATA, exist_ok=True)
    for name, url in FILES.items():
        try:
            fetch(name, url, args.force)
        except Exception as e:  # noqa: BLE001
            print(f"\n  FAILED {name}: {e}\n  Download it by hand from {url} into {DATA}")
            if isinstance(e, urllib.error.URLError) and "CERTIFICATE_VERIFY_FAILED" in str(e):
                # Some servers (UCSC) omit an intermediate certificate; browsers and Windows fetch it
                # themselves, Python does not. Windows' own curl verifies the certificate properly:
                print(f'  e.g. on Windows:  curl.exe -L -o "{os.path.join(DATA, name)}" {url}')
            sys.exit(1)
    print("Done. Next: py scripts/build_variant_db.py")


if __name__ == "__main__":
    main()
