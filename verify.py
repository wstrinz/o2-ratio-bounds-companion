"""Verify pristine inputs and regenerate both proof receipts."""
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent

def main():
    if getattr(sys.flags, "optimize", 0):
        raise SystemExit("Run without -O or PYTHONOPTIMIZE.")
    from flint import __version__
    if __version__ != "0.9.0":
        raise SystemExit("Use python-flint==0.9.0.")

    entries = {}
    for line in (ROOT / "SHA256SUMS.txt").read_text(encoding="ascii").splitlines():
        digest, name = line.split("  ", 1)
        source = (ROOT / name).resolve(strict=True)
        if (not source.is_relative_to(ROOT) or name in entries
                or sha256(source.read_bytes()).hexdigest() != digest):
            raise SystemExit(f"Manifest verification failed: {name}")
        entries[name] = source
    if len(entries) != 15:
        raise SystemExit("Expected 15 pinned files.")

    env = dict(os.environ)
    env.pop("PYTHONOPTIMIZE", None)
    with TemporaryDirectory(prefix="o2-ratio-replay-") as tmp:
        run = Path(tmp)
        for name, source in entries.items():
            dest = run / name
            dest.parent.mkdir(exist_ok=True, parents=True)
            shutil.copyfile(source, dest)
        subprocess.run([sys.executable, "-B", "helium_review/replay_shuttle.py"],
                       check=True, cwd=run, env=env)
        subprocess.run([sys.executable, "-B", "interval_audit/certify_ratio_extension.py",
                        "--output", "extension.json"], check=True, cwd=run, env=env)
        for generated, reference in [
            ("helium_review/shuttle-proof.json", "helium_review/evidence/shuttle-proof.json"),
            ("extension.json", "interval_audit/ratio-extension-results.json"),
        ]:
            if json.loads((run / generated).read_bytes()) != json.loads((run / reference).read_bytes()):
                raise SystemExit(f"Recomputed receipt differs from reference: {generated}")
    print("PASS: 15 pinned inputs, both replay stages, both regenerated receipts.")

if __name__ == "__main__":
    main()

