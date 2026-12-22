"""Run a real checkpoint and continuation in separate processes in a fresh directory."""
from pathlib import Path
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
index = "24656612409362292590186"


def run(flag, directory):
    proc = subprocess.run([exe, flag], cwd=directory, text=True, capture_output=True,
                          timeout=20)
    if proc.returncode:
        raise RuntimeError(proc.stderr or proc.stdout)
    return proc.stdout


def check(ok, message):
    if not ok:
        raise RuntimeError(message)


with tempfile.TemporaryDirectory() as work:
    folder = Path(work)
    first = run("--checkpoint", folder)
    check("START OF ITERATION" not in first, "A batch ran too early.")
    check((folder / "queue.csv").read_text() == f"48,{index}\n", "Queue mismatch.")
    check((folder / "best.csv").read_text().strip() == f"0.000101706,48,{index}",
          "Saved value mismatch.")
    print("Process 1 saved one S = 48 input and exited before processing it.")
    second = run("--resume", folder)
    check(second.count("START OF ITERATION") == 1, second)
    check(f"For S == 48 current maximum frequency is == 0.000101706 with m == {index}" in second, second)
    check("Maximum frequency of == 7.44288e-05" in second and "for S == 50" in second, second)
    check("Number of remaining unprocessed elements == 0" in second, second)
    print("Process 2 read the saved input and finished with zero pending inputs.")
