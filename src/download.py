import ssl
from pathlib import Path
from urllib.request import urlopen

import certifi

PROJECT_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = PROJECT_ROOT / "data"

PDB_IDS = ("6B3Q", "6BF8")


SSL_CONTEXT = ssl.create_default_context(cafile=certifi.where())


def download(pdb_id):
    """Fetch one mmCIF file and return the path it was saved to."""
    url = f"https://files.rcsb.org/download/{pdb_id}.cif"
  
    with urlopen(url, timeout=60, context=SSL_CONTEXT) as response:
        content = response.read()

    
    if not content.startswith(f"data_{pdb_id}".encode()):
        raise ValueError(f"{url} did not return the mmCIF file for {pdb_id}")

    path = DATA_DIR / f"{pdb_id}.cif"
    path.write_bytes(content)
    return path


def main():
    DATA_DIR.mkdir(exist_ok=True)
    for pdb_id in PDB_IDS:
        path = download(pdb_id)
        print(f"{pdb_id}: saved {path.stat().st_size:,} bytes to {path.relative_to(PROJECT_ROOT)}")


if __name__ == "__main__":
    main()
