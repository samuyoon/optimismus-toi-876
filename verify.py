"""Check the public snapshot offline with Python 3.10+."""
import hashlib
from pathlib import Path
import subprocess
import sys

from analysis.archives.verify import verify_archives

root = Path(__file__).resolve().parent


def digest(data):
    return hashlib.sha256(data).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def main():
    entries = (root / "SHA256SUMS").read_text().splitlines()
    for line in entries:
        expected, name = line.split("  ", 1)
        require(digest((root / name).read_bytes()) == expected, name)
    print(f"Verified {len(entries)} files.", flush=True)
    verify_archives()
    subprocess.run([sys.executable, str(root / "review/verify_tess.py")], check=True)
    subprocess.run([sys.executable, str(root / "analysis/threshold/verify.py")], check=True)


if __name__ == "__main__":
    main()
