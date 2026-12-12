"""Reproduce the archived quantitative checks and the adversarial review controls."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent

def check_inputs():
    rows = (ROOT / "INPUTS.sha256").read_text().splitlines()
    for row in rows:
        digest, name = row.split("  ", 1)
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"SHA-256 mismatch: {name}")
    print(f"PASS SHA-256 for {len(rows)} original and derived evidence files", flush=True)

def check_equal(data, reference, label):
    if data != reference:
        raise ValueError(f"Unexpected {label}")
    print(f"PASS {label}", flush=True)

def quantitative(work):
    # The original POSIX script invokes python3 by name. Reuse this interpreter.
    (work / "python3").symlink_to(sys.executable)
    env = dict(os.environ, PATH=str(work) + os.pathsep + os.environ.get("PATH", os.defpath))
    witness = work / "order20.json"
    result = subprocess.run(["sh", ROOT / "quantitative/replay.sh",
                             ROOT / "controls/m_p2_20.txt", witness], cwd=work,
                            env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    sys.stdout.buffer.write(result.stdout)
    sys.stdout.flush()
    result.check_returncode()
    pinned = (ROOT / "quantitative/replay.log").read_bytes()
    check_equal(result.stdout, pinned, "complete quantitative replay transcript")
    check_equal(result.stdout + b"exit 0\n", (ROOT / "review/replay_quant.log").read_bytes(),
                "independent review quantitative transcript")
    check_equal(witness.read_bytes(), (ROOT / "certificates/order20-tangent.json").read_bytes(),
                "order-20 tangent certificate")
    check_equal(subprocess.check_output([sys.executable, "-B", ROOT / "quantitative/doubled.py"]),
                (ROOT / "certificates/generalized-double-block.txt").read_bytes(),
                "generalized-double local block")
    for name in ("original", "refined"):
        stream = (ROOT / f"certificates/{name}-blocks.txt").read_bytes()
        digest_line = hashlib.sha256(stream).hexdigest() + "  " + name
        if digest_line.encode() not in result.stdout.splitlines():
            raise ValueError(f"Regenerated {name} stream does not match bundled blocks")
    print("PASS regenerated and supplied block streams have identical SHA-256", flush=True)

def review():
    labels = subprocess.check_output([sys.executable, "-B", ROOT / "review/labels.py"])
    check_equal(labels, b"failures [] 0\n", "signed-label enumeration for M = 2 through 22")
    check_equal(labels, (ROOT / "review/labels.log").read_bytes(), "archived signed-label transcript")
    # Review timing varies. Compare the ordered mathematical verdicts, covering
    # every expected order and detecting the script's skipped-trial error path.
    observed = []
    for seed, trials in ((12122026, 2), (12122027, 1)):
        data = subprocess.check_output([sys.executable, "-B", ROOT / "review/spot.py",
                                        str(seed), str(trials), ROOT / "quantitative"], text=True)
        passes = [line for line in data.splitlines() if line.startswith("PASS ")]
        if len(passes) != 6 * trials or "arrange failed" in data:
            raise ValueError(f"Incomplete generalized-double control for seed {seed}")
        observed.extend(passes)
    archived = (ROOT / "review/spot_doubled.log").read_text().splitlines()
    check_equal(observed, [s for s in archived if s.startswith("PASS ")],
                "18 generalized-double endpoint controls with documented replay seeds")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("group", choices=("all", "hashes", "quantitative", "review"),
                        nargs="?", default="all")
    group = parser.parse_args().group
    if sys.version_info < (3, 10) or not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        raise SystemExit("Use Python 3.10+ with assertions enabled and PYTHONOPTIMIZE unset.")
    check_inputs()
    if group in ("all", "quantitative"):
        with TemporaryDirectory() as folder:
            quantitative(Path(folder))
    if group in ("all", "review"):
        review()
