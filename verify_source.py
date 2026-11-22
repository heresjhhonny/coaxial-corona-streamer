"""Check the files of this model release against the published SHA-256 manifest."""

import hashlib
import json
import sys
from pathlib import Path


def main():
    root = Path(__file__).resolve().parent
    entries = json.loads((root / "SHA256.json").read_text(encoding="utf-8"))
    failures = []
    for name, expected in entries.items():
        path = (root / name).resolve()
        if root not in path.parents or not path.is_file():
            failures.append(f"Missing or invalid file: {name}")
        elif hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            failures.append(f"Checksum mismatch: {name}")
    if failures:
        print("\n".join(failures), file=sys.stderr)
        return 1
    print(f"Verified {len(entries)} model release files.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
