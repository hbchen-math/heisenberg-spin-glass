"""Run a section, an individual calculation, or the entire verification suite."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parent


def execute(row):
    # Run from a clean copy so that no existing logs or binaries can affect a check.
    source = ROOT / row["file"]
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1", PYTHONHASHSEED="0")
    env.pop("PYTHONOPTIMIZE", None)
    env.pop("PYTHONPATH", None)
    started = time.monotonic()
    with tempfile.TemporaryDirectory(prefix="heis-") as td:
        base = Path(td)
        shutil.copytree(ROOT / "checks", base / "checks", ignore=shutil.ignore_patterns("__pycache__"))
        wd = (base / row["file"]).parent
        if source.suffix == ".cpp":
            binary = str(base / "check")
            compiler = [env.get("CXX", "g++"), source.name, *row["flags"], "-o", binary]
            proc = subprocess.run(compiler, cwd=wd, env=env, capture_output=True)
            if proc.returncode:
                return proc.returncode, proc.stdout, proc.stderr, time.monotonic() - started
            cmd = [binary]
        else:
            cmd = [sys.executable, "-B", source.name]
        proc = subprocess.run(cmd + row.get("args", []), cwd=wd, env=env, capture_output=True)
        if source.name == "connected_wick.py" and not proc.returncode:
            if (wd/"wick_connected.tsv").read_bytes() != (source.parent/"wick_connected.tsv").read_bytes():
                return 1, proc.stdout, b"Mismatch in the order-seven table", time.monotonic() - started
        return proc.returncode, proc.stdout, proc.stderr, time.monotonic() - started


def integrity():
    count = 0
    for line in (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, rel = line.split("  ", 1)
        path = ROOT / rel
        if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError("Missing or modified file: " + rel)
        count += 1
    if not count:
        raise ValueError("Empty digest list")
    print(f"Integrity checks passed for {count} files.", flush=True)


def compare(row, out):
    """Check terminal numerators before comparing the full reference output."""
    name = row["id"]
    if name == "verify_rk.py":
        s = int(out.strip())
        if not 0 < s * 10**4 < 622 * 512**3 * 10**24:
            raise ArithmeticError("O075, Section 5: bound failed")
    if name in {"verify_rk2.cpp", "verify_magnetic.cpp", "f4cert.cpp"}:
        a,b = map(int, out.splitlines()[0].split()[:2])
        s = a * 10**9 + b
        if not (0 <= b < 10**9 and 0 < s * 10**8 < 2163**2 * 512**3 * 10**14):
            raise ArithmeticError("O075, Section 4: squared bound failed")
    ref = (ROOT / row["expected"]).read_bytes().splitlines()
    got = out.splitlines()
    if not ref:
        raise ValueError("Empty reference output")
    if ref != got:
        i = next((j for j,(a,b) in enumerate(zip(ref,got)) if a != b), min(len(ref),len(got)))
        old = ref[i:i+1]
        new = got[i:i+1]
        raise ValueError(f"Reference output differs at line {i+1}. Expected {old!r}, observed {new!r}")


def verify(row, log):
    name = row["id"]
    try:
        code, out, err, secs = execute(row)
        if log is not None:
            (log / (name+".txt")).write_bytes(out)
            (log / (name+".stderr")).write_bytes(err)
        if code:
            raise RuntimeError(f"exit {code}, " + (err or out).decode(errors="replace")[-850:])
        if row["type"] == "experiment":
            tag = "RAN (exploratory)"
        else:
            compare(row, out)
            tag = "PASS"
        print(f"{tag}  {name}  {secs:.1f} s", flush=True)
        return True
    except Exception as exc:
        print(f"FAIL  {name}  {exc}", file=sys.stderr, flush=True)
        return False


def matches(row, key):
    import re
    key = key.lower()
    return (key in (row["id"].lower(), row["file"].lower(), row["target"].lower())
            or re.search(r"\b" + re.escape(key) + r"\b",row["target"].lower()) is not None)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--list", action="store_true", help="list selected programs and exit")
    ap.add_argument("--integrity", action="store_true", help="check SHA-256 digests only")
    ap.add_argument("--logs", type=Path, help="write each run's stdout and stderr in this directory")
    ap.add_argument("--jobs", type=int, default=1, help="number of simultaneous programs")
    group = ap.add_mutually_exclusive_group()
    group.add_argument("--quick", action="store_true", help="short standard-library checks for A150 and P118")
    group.add_argument("--experiments", action="store_true", help="only run exploratory programs")
    group.add_argument("--only", nargs="+", metavar="ID", help="section, quoted chapter or full filename")
    args = ap.parse_args()
    if args.jobs < 1:
        ap.error("--jobs must be positive")
    if not __debug__:
        ap.error("Run without -O, -OO or PYTHONOPTIMIZE")
    try:
        integrity()
    except (OSError, ValueError) as exc:
        ap.error(str(exc))
    if args.integrity:
        return 0
    rows = [r for r in json.loads((ROOT / "manifest.json").read_text(encoding="utf-8"))
            if r["type"] != "support"]
    if args.quick:
        rows = [r for r in rows if r["id"] in {"verify_A150.py", "verify_P118.py"}]
    elif args.only:
        for key in args.only:
            if not any(matches(r,key) for r in rows):
                ap.error(f"No executable check matches {key!r}")
        rows = [r for r in rows if any(matches(r,key) for key in args.only)]
    else:
        rows = [r for r in rows if (r["type"] == "experiment") == args.experiments]
    if not rows:
        ap.error("No checks selected")
    print("Selected", dict(Counter(r["type"] for r in rows)), flush=True)
    if args.list:
        for r in rows:
            print(r["id"], r["type"], r["target"], sep="\t")
        return 0
    if args.logs:
        log = args.logs.resolve()
        if ROOT == log or ROOT in log.parents:
            ap.error("Choose a log directory outside the verification directory")
        log.mkdir(exist_ok=True, parents=True)
    with ThreadPoolExecutor(args.jobs) as pool:
        ok = list(pool.map(lambda r: verify(r, args.logs), rows))
    print(f"Completed {sum(ok)} of {len(rows)} without errors.")
    return 0 if all(ok) else 1


if __name__ == "__main__":
    sys.exit(main())
