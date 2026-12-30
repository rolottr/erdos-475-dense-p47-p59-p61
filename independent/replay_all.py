"""Stream every layer to the independent C checker while hashing its bytes."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
import sys


def replay(layer):
    p, k = str(layer["p"]), str(layer["k"])
    digest = hashlib.sha256()
    with subprocess.Popen([bin_dir / "solve", p, k, "1"], stdout=subprocess.PIPE) as solver, \
         subprocess.Popen([bin_dir / "check", p, k], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as checker:
        with checker.stdin:
            for chunk in iter(lambda: solver.stdout.read(1 << 20), b""):
                digest.update(chunk)
                checker.stdin.write(chunk)
        summary = checker.stdout.read().decode().strip()
        if solver.wait() or checker.wait() or "VERIFY_STREAM_PASS" not in summary:
            raise RuntimeError(f"Pipeline failed for p={p} k={k}")
    if digest.hexdigest() != layer["stream_sha256"]:
        raise ValueError(f"Stream digest mismatch for p={p} k={k}")
    print(summary, "SHA256 OK", flush=True)


if __name__ == "__main__":
    bin_dir = Path(sys.argv[1])
    layers = json.loads(Path("witnesses.json").read_bytes())["layers"]
    with ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(replay, sorted(layers, key=lambda row: -row["orbits"])))
