"""Download the full dataset from Zenodo, check it and unpack it into data/.

    python code/python/download.py                          # all three scenarios (8.4 GB)
    python code/python/download.py --scenario two_source    # or only one: single_source, two_source, three_source

Downloads <scenario>.zip and SHA256SUMS.txt from the Zenodo record, checks the SHA-256 checksum, unpacks the
capture folders into data/ (next to setup.json and captures.json) and deletes the archive (--keep to keep it).
An interrupted download resumes where it stopped. Standard library only.
"""
import argparse
import hashlib
from pathlib import Path
import sys
import urllib.request
import zipfile

ZENODO_RECORD = None          # the record number of https://doi.org/10.5281/zenodo.<number>, set at publication
SCENARIOS = ("single_source", "two_source", "three_source")
DATA_DIR = Path(__file__).resolve().parents[2] / "data"
CHUNK = 1 << 20


BASE_URL = "https://zenodo.org/records/{record}/files"


def url(base, record, name):
    return f"{base.format(record=record)}/{name}?download=1"


def fetch(src, dst):
    part = dst.with_name(dst.name + ".part")
    done = part.stat().st_size if part.exists() else 0
    req = urllib.request.Request(src, headers={"Range": f"bytes={done}-"} if done else {})
    with urllib.request.urlopen(req) as r:
        if done and r.status != 206:          # server ignored the range: start again
            done = 0
        total = done + int(r.headers.get("Content-Length", 0))
        with open(part, "ab" if done else "wb") as f:
            while True:
                buf = r.read(CHUNK)
                if not buf:
                    break
                f.write(buf)
                done += len(buf)
                if total:
                    print(f"\r  {dst.name}: {done / 1e9:6.2f} / {total / 1e9:.2f} GB", end="", flush=True)
    print()
    part.replace(dst)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for buf in iter(lambda: f.read(CHUNK), b""):
            h.update(buf)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--scenario", choices=SCENARIOS, action="append", help="default: all three")
    ap.add_argument("--record", default=ZENODO_RECORD, help="Zenodo record number")
    ap.add_argument("--data-dir", type=Path, default=DATA_DIR)
    ap.add_argument("--keep", action="store_true", help="keep the zip archives after unpacking")
    ap.add_argument("--base-url", default=BASE_URL, help="download location (a mirror); default: the Zenodo record")
    args = ap.parse_args()
    if not args.record and "{record}" in args.base_url:
        sys.exit("The Zenodo record is not published yet (ZENODO_RECORD in download.py). "
                 "Use the samples in data/ or contact the authors.")
    args.data_dir.mkdir(parents=True, exist_ok=True)

    sums_file = args.data_dir / "SHA256SUMS.txt"
    fetch(url(args.base_url, args.record, "SHA256SUMS.txt"), sums_file)
    sums = {}
    for line in sums_file.read_text().splitlines():
        if line.strip():
            digest, name = line.split(maxsplit=1)
            sums[name.lstrip("*")] = digest

    for scenario in args.scenario or SCENARIOS:
        name = f"{scenario}.zip"
        zpath = args.data_dir / name
        if not (zpath.exists() and sha256(zpath) == sums[name]):
            fetch(url(args.base_url, args.record, name), zpath)
            print(f"  checking {name} ...")
            if sha256(zpath) != sums[name]:
                sys.exit(f"{name}: checksum mismatch; delete it and run again")
        with zipfile.ZipFile(zpath) as z:
            members = z.namelist()
            bad = [m for m in members if m.startswith(("/", "\\")) or ".." in Path(m).parts]
            if bad:
                sys.exit(f"{name}: unexpected paths {bad[:3]}")
            print(f"  unpacking {len(members)} files into {args.data_dir} ...")
            z.extractall(args.data_dir)
        if not args.keep:
            zpath.unlink()
    print("done")


if __name__ == "__main__":
    main()
