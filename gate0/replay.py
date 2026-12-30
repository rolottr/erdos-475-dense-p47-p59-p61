"""Replay each packet in a disposable copy and compare its public receipt."""
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
MODES = {
    "r1": ["collision", "permutation", "height", "nullity"],
    "r1_falsifier": ["collision", "missing_orbit", "gram_tight", "nullstellensatz_gcd"],
}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def run(script, *args, fault=False):
    result = subprocess.run([sys.executable, script, *args], stdout=subprocess.PIPE)
    if result.returncode != (10 if fault else 0) or (fault and b"VIOLATION:" not in result.stdout):
        raise RuntimeError(f"{script.name} {args} exit {result.returncode}: {result.stdout!r}")
    return result.stdout


def confirm(output, *markers):
    for marker in markers:
        if marker not in output:
            raise RuntimeError(f"Missing {marker!r} in {output!r}")


def replay(packet, scratch):
    name = packet.name
    work = shutil.copytree(packet, scratch / name)
    manifest = json.loads((packet / "constants.json").read_bytes())
    script = work / manifest["script"]
    if digest(script.read_bytes()) != manifest["script_sha256"]:
        raise ValueError(f"{name} script digest mismatch")
    for doc in packet.glob("*.md"):
        for key, value in re.findall(r"<!-- const:(\w+) -->(.*?)<!-- /const -->", doc.read_text()):
            if value != manifest["constants"][key]:
                raise ValueError(f"{doc.name}: {key} mismatch")
    if name in MODES:
        for mode in MODES[name]:
            run(script, "--self-test", mode, fault=True)
            confirm(run(script, "--control", mode), b"CONTROL_OK")
        output = run(script)
        if name == 'r1_falsifier':
            confirm(run(script, '--coefficients'), b'Exact coefficient vectors confirmed')
    else:
        (work / "constants.json").unlink()
        if name == "campaign":
            confirm(run(script, "--self-test"), b"VIOLATION: P5 moment barrier",
                    b"VIOLATION: wave1 check failed: Invalid witness", b"CONTROL_OK")
            output = run(script, "--write-constants")
        else:
            run(script, "--plant", fault=True)
            confirm(run(script, "--self-test"), b"VIOLATION:", b"CONTROL_OK")
            output = run(script)
        if json.loads((work / "constants.json").read_bytes()) != manifest:
            raise ValueError(f"{name} regenerated constants differ")
    receipt = {
        "script": script.name,
        "script_sha256": manifest["script_sha256"],
        "stdout_bytes": len(output),
        "stdout_sha256": digest(output),
        "exit_code": 0,
        "status": "pass",
    }
    target = packet / "gate0_receipt.json"
    recorded = json.loads(target.read_bytes())
    if any(recorded.get(k) != v for k,v in receipt.items()):
        raise ValueError(f"{name} receipt mismatch")
    print(f"{name}: verified constants, controls and receipt {receipt['stdout_sha256']}", flush=True)


if __name__ == "__main__":
    if sys.argv[1:]:
        raise SystemExit("usage: replay.py")
    with tempfile.TemporaryDirectory() as temp:
        for name in ["gluing_checks", "moment_checks", "obstruction_checks",
                     "rank_checks", "campaign", "r1", "r1_falsifier"]:
            replay(ROOT / name, Path(temp))
