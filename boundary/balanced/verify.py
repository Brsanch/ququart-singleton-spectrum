"""Recompute the 6+6 extension of the published lift checks. Inputs stay read-only."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import tempfile

import rejections

PREFIX = Path(__file__).resolve().parent
DIGESTS = {
    "reps.txt": "85d00b654d65366b38eda1c5f7eee1ffc8361190c66df251694504a9323115eb",
    "rows.txt": "6de613b0d51bf61857b6a134588c3562d1ffcd34b1e888b8227efc4f44502c9f",
}


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("public_root", type=Path)
    parser.add_argument("--audit", action="store_true",
                        help="also check all edge decisions and the two clique partitions")
    args = parser.parse_args()
    root = args.public_root.resolve(strict=True)
    for name, expected in DIGESTS.items():
        path = root / "quantum" / name
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise SystemExit(f"Input digest mismatch for {path}")
    with tempfile.TemporaryDirectory(prefix="balanced-") as tmp:
        exe = Path(tmp) / "balanced"
        subprocess.run([os.environ.get("CXX", "c++"), "-O3", "-std=c++17",
                        PREFIX / "balanced.cpp", "-o", exe], check=True)
        result = subprocess.run([exe, root] + (["--audit", tmp] if args.audit else []),
                                capture_output=True)
        if result.returncode:
            raise SystemExit(result.stderr.decode(errors="replace") or "Computation failed")
        for name, actual in (("cases.tsv", result.stdout), ("counts.txt", result.stderr)):
            if (PREFIX/name).read_bytes() != actual:
                raise SystemExit(f"Recomputed {name} differs from archive")
        print(result.stderr.decode("ascii"), end="")
        print("Balanced records and counts agree.")
        if args.audit:
            rejections.record(root, Path(tmp))


if __name__ == "__main__":
    main()
