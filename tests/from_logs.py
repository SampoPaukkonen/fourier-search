"""Recompute the distinct running maxima from the private Run_datas ZIP, if available."""
import csv
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import zipfile

if len(sys.argv) != 3:
    raise SystemExit("Usage: from_logs.py path/to/check_values path/to/Run_datas.zip")
pattern = re.compile(rb"For S == (\d+) current maximum frequency is == ([^ ]+) with m == (\d+)")
records = set()
with zipfile.ZipFile(sys.argv[2]) as archive:
    for name in archive.namelist():
        if "/Logs/" not in "/" + name or "/Failed/" in name or not name.endswith(".txt"):
            continue
        for level, value, index in pattern.findall(archive.read(name)):
            records.add((int(level), int(index), value.decode("ascii")))
if not records:
    raise SystemExit("No running maxima found.")
with tempfile.TemporaryDirectory() as tmp:
    path = Path(tmp) / "points.csv"
    with path.open("w", newline="") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(["S", "m", "value"])
        writer.writerows(sorted(records))
    subprocess.run([Path(sys.argv[1]).resolve(), path], check=True)
