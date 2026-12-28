#!/usr/bin/env python3
"""Fetch selected public reference inputs, accepting only the pinned bytes."""
import argparse
import hashlib
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "downloads"
TMR = "https://tmbwg.github.io/turbmodels/"
GRC = "https://www.grc.nasa.gov/www/wind/valid/raetaf/"
CRM = "https://commonresearchmodel.larc.nasa.gov/wp-content/uploads/sites/7/2013/03/"


def url(key):
    group, name = key.split("/")
    if group == "crm":
        return CRM + name
    if group == "onera_m6":
        if name.endswith(".igs"):
            return TMR + "Onerawingnumerics_grids/" + name
        return TMR + "Onerawingnumerics_val/" + ("SA/" if name.startswith("CFL3D") else "") + name
    if group == "naca0012":
        return TMR + "NACA0012_validation/" + name
    if group == "rae2822":
        return GRC + ("raetaf04/" if name == "cp.exp.gen" else "") + name
    raise ValueError(key)


def verify(path, digest):
    actual = hashlib.sha256(path.read_bytes()).hexdigest()
    if actual != digest:
        raise ValueError(f"{path} SHA-256 mismatch. Expected {digest}, found {actual}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("group", choices=["crm", "m6", "references", "all"])
    parser.add_argument("--verify", action="store_true", help="only check files already present")
    parser.add_argument("--dest", type=Path, default=DATA)
    args = parser.parse_args()
    for line in (DATA / "SHA256SUMS").read_text().splitlines():
        digest, key = line.split()
        group = "crm" if key.startswith("crm/") else "m6" if key.endswith(".igs") else "references"
        if args.group not in (group, "all"):
            continue
        path = args.dest / key
        if not args.verify and not path.exists():
            path.parent.mkdir(parents=True, exist_ok=True)
            with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as temp:
                tmp = Path(temp.name)
            try:
                print("Fetching", url(key), flush=True)
                subprocess.run(["curl", "--proto", "=https", "--proto-redir", "=https", "-fsSL",
                                "--retry", "2", "--connect-timeout", "25", "--max-time", "1200", "-o", str(tmp), url(key)], check=True)
                verify(tmp, digest)
                tmp.replace(path)
            finally:
                tmp.unlink(missing_ok=True)
        verify(path, digest)
        print("Verified", key)


if __name__ == "__main__":
    main()
