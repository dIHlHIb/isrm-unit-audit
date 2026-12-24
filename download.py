"""Retrieve only listed public inputs on request. No extraction, credentials or uploads."""
from pathlib import Path
import argparse
import hashlib
import io
import json
import shutil
import time
import urllib.request
import zipfile

ROOT = Path(__file__).resolve().parent
FILES = json.loads((ROOT / "sources.json").read_bytes())
GROUPS = sorted({r["group"] for r in FILES.values()})
BASE = [g for g in GROUPS if g not in ("epa", "wrf", "budget")]


def checked(name, b):
    r = FILES[name]
    if len(b) == r["bytes"] and hashlib.sha256(b).hexdigest() == r["sha256"]:
        return b
    # Europe PMC can repackage identical attachments with a different timestamp.
    if "members" in r:
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            for path, expected in r["members"].items():
                if z.namelist().count(path) != 1 or z.getinfo(path).file_size > 40_000_000:
                    raise ValueError(f"Unexpected ZIP directory in {name}")
                if hashlib.sha256(z.read(path)).hexdigest() != expected:
                    raise ValueError(f"Changed attachment in {name}")
        return b
    raise ValueError(f"Size or SHA-256 mismatch for {name}")


def retrieve(name):
    r = FILES[name]
    if not r["url"].startswith("https://"):
        raise ValueError(name)
    headers = {"User-Agent": "ISRM-unit-audit/1.0"}
    if "range" in r:
        first, last = r["range"]
        headers["Range"] = f"bytes={first}-{last}"
    for attempt in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(r["url"], headers=headers), timeout=90) as f:
                if "range" in r and (f.status != 206 or not f.headers.get(
                        "Content-Range", "").startswith(f"bytes {first}-{last}/")):
                    raise ValueError(f"Server did not return the requested range for {name}")
                return checked(name, f.read(r["bytes"] + (2_000_000 if "members" in r else 1)))
        except OSError:
            if attempt == 2:
                raise
            time.sleep(2 ** attempt)


def read(name, folder, fetch=False):
    if name not in FILES or Path(name).is_absolute() or ".." in Path(name).parts:
        raise ValueError("Unknown input")
    path = folder / name
    if path.is_file():
        return checked(name, path.read_bytes())
    if not fetch:
        raise FileNotFoundError(f"{name} missing. Supply a verified cache or use --fetch.")
    if shutil.disk_usage(folder.resolve() if folder.exists() else ROOT).free < 8 * 1024**3:
        raise RuntimeError("Insufficient disk space")
    b = retrieve(name)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("xb") as f:
        f.write(b)
    return b


def load(folder, groups, fetch):
    for name, spec in FILES.items():
        if spec["group"] in groups:
            read(name, folder, fetch)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=ROOT / "inputs")
    p.add_argument("--fetch", action="store_true", help="enable public HTTPS GET requests for missing files")
    p.add_argument("--groups", nargs="+", choices=GROUPS, default=BASE)
    args = p.parse_args()
    load(args.cache, args.groups, args.fetch)
    print("All requested files verified.")
