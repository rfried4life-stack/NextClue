"""Step 1: download the public data (~40 MB total) into data/.

  hp.obo, phenotype.hpoa, genes_to_disease.txt  <- Human Phenotype Ontology latest release
  all_phenopackets.zip                           <- Phenopacket Store latest release (unzipped)
"""
import os
import sys
import urllib.request
import zipfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")

HPO = "https://github.com/obophenotype/human-phenotype-ontology/releases/latest/download/"
FILES = {
    "hp.obo": HPO + "hp.obo",
    "phenotype.hpoa": HPO + "phenotype.hpoa",
    "genes_to_disease.txt": HPO + "genes_to_disease.txt",
    "all_phenopackets.zip":
        "https://github.com/monarch-initiative/phenopacket-store/releases/latest/download/all_phenopackets.zip",
}

# Optional (--extras, ~100 MB): evidence for diseases nobody has described yet
EXTRAS = {
    # gene constraint (LOEUF). v4.1 values match v4.1.2; only the rank/bin columns were fixed later.
    "gnomad.v4.1.constraint_metrics.tsv":
        "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/"
        "gnomad.v4.1.constraint_metrics.tsv",
    "HMD_HumanPhenotype.rpt": "https://www.informatics.jax.org/downloads/reports/HMD_HumanPhenotype.rpt",
    "rna_tissue_consensus.tsv.zip": "https://www.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip",
}


def fetch(name, url):
    dest = os.path.join(DATA, name)
    if os.path.exists(dest):
        print(f"  have {name}")
        return dest
    print(f"  downloading {name} ...")
    req = urllib.request.Request(url, headers={"User-Agent": "twentygenes-research-script"})
    with urllib.request.urlopen(req) as r, open(dest + ".part", "wb") as fh:
        fh.write(r.read())
    os.replace(dest + ".part", dest)
    print(f"    {os.path.getsize(dest) / 1e6:.1f} MB")
    return dest


def main():
    os.makedirs(DATA, exist_ok=True)
    files = dict(FILES)
    if "--extras" in sys.argv:
        files.update(EXTRAS)
    for name, url in files.items():
        try:
            fetch(name, url)
        except Exception as e:  # noqa: BLE001
            print(f"  FAILED {name}: {e}\n  Download it by hand from {url} into {DATA}")
            sys.exit(1)
    out = os.path.join(DATA, "phenopackets")
    if not os.path.isdir(out):
        print("  unzipping phenopackets ...")
        with zipfile.ZipFile(os.path.join(DATA, "all_phenopackets.zip")) as z:
            z.extractall(out)
    print("Done. Record the release versions in your notes (see the #version lines in each file).")


if __name__ == "__main__":
    main()
