"""Replay the complete constructed checks using only the standard library.

Run with: python -I -B -S -X utf8 verify.py
A mismatch is an error. This entry point never rewrites expected results.
"""
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys


HOME = Path(__file__).resolve().parent
TESTS = ("check_grids", "check_insertion", "check_continuous", "check_budget",
         "check_lower", "check_dag", "check_caps", "check_boxes", "check_peaks",
         "check_interfaces", "check_examples", "check_strict",
         "check_api", "check_forty")
SOURCES = tuple(name+".py" for name in (*TESTS, "demo", "recovery", "descending", "verify"))


def file(name):
    path = HOME / name
    if not path.is_file() or path.is_symlink() or path.resolve() != path:
        raise RuntimeError(f"expected a regular local file: {name}")
    return path


def run(name):
    result = subprocess.run([sys.executable, "-I", "-B", "-S", "-X", "utf8",
                             str(file(name+".py"))], cwd=HOME, check=False,
                            stdin=subprocess.DEVNULL, capture_output=True,
                            text=True, encoding="utf-8")
    if result.returncode or result.stderr:
        raise RuntimeError(f"{name} failed ({result.returncode}): {result.stderr[-1100:]}")
    return result.stdout.rstrip() if name == "demo" else json.loads(result.stdout)


def exact(a, b):
    """Compare JSON types as well as values. In particular, True is not 1."""
    if type(a) is not type(b):
        return False
    if isinstance(a, dict):
        return a.keys() == b.keys() and all(exact(a[k], b[k]) for k in a)
    if isinstance(a, list):
        return len(a) == len(b) and all(exact(x, y) for x, y in zip(a, b))
    return a == b


def main():
    if sys.version_info < (3, 11):
        raise RuntimeError("Python 3.11 or newer required")
    expected = json.loads(file("expected.json").read_text(encoding="utf-8"))
    if set(expected) != {"schema", "sha256", "answers"} or type(expected["schema"]) is not int or expected["schema"] != 1:
        raise ValueError("unexpected verification format")
    actual = {key:sha256(file(key).read_bytes()).hexdigest() for key in SOURCES}
    if actual != expected["sha256"]:
        changed = [key for key in sorted(actual.keys() | expected["sha256"].keys())
                   if actual.get(key) != expected["sha256"].get(key)]
        raise ValueError("source or newline mismatch: "+", ".join(changed))
    if set(expected["answers"]) != set(TESTS) | {"demo"}:
        raise ValueError("unexpected check list")
    for name in (*TESTS, "demo"):
        answer = run(name)
        if not exact(answer, expected["answers"][name]):
            raise AssertionError(f"answer mismatch: {name}")
        print("PASS", name, flush=True)
    print(f"Verified {len(TESTS)} constructed suites and the demonstration on Python", sys.version.split()[0])


if __name__ == "__main__":
    main()
