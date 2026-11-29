"""
Step 1 - Download the genomes listed in data/accessions.csv from NCBI GenBank.

Usage:
    python scripts/01_download.py --email you@example.com

NCBI asks every user of its E-utilities to identify themselves with an e-mail
address. The files are saved to data/raw/ (ignored by git, because anyone can
download them again with this script).
"""
import argparse
import csv
import time
from pathlib import Path

from Bio import Entrez

ROOT = Path(__file__).resolve().parents[1]
ACCESSIONS = ROOT / "data" / "accessions.csv"
RAW = ROOT / "data" / "raw"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--email", required=True, help="your e-mail address (NCBI requirement)")
    args = parser.parse_args()
    Entrez.email = args.email

    RAW.mkdir(parents=True, exist_ok=True)
    with open(ACCESSIONS) as fh:
        accessions = [row["accession"] for row in csv.DictReader(fh)]

    for acc in accessions:
        out = RAW / f"{acc}.gb"
        if out.exists():
            print(f"{acc}: already downloaded")
            continue
        handle = Entrez.efetch(db="nuccore", id=acc, rettype="gb", retmode="text")
        out.write_text(handle.read())
        handle.close()
        print(f"{acc}: saved to {out.relative_to(ROOT)}")
        time.sleep(0.4)  # stay below NCBI's limit of 3 requests per second


if __name__ == "__main__":
    main()
