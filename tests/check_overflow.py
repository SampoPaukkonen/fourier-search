"""Compare the two unmodified 2024 diagnostic programs at S = 63, m = 2^62."""
import math
from pathlib import Path
import re
import subprocess
import sys


def factors(program):
    text = subprocess.run([Path(program).resolve()], capture_output=True,
                          text=True, timeout=15, check=True).stdout
    rows = re.findall(r"^\((\d+), (\d+)\) == (\S+)$", text, re.MULTILINE)
    table = {(int(i), int(j)): float(x) for i, j, x in rows}
    if len(rows) != 2080 or set(table) != {(i, j) for i in range(64) for j in range(64-i)}:
        raise ValueError(f"{program} did not print the expected triangle")
    return table


def reference(i, j):
    # The modulo calculation is exact. Only compare the final printed digits.
    modulus = 3 ** (j + 1)
    residue = (1 << (125 - i)) % modulus
    weight = abs(math.cos(math.pi * (residue / modulus)))
    return float(format(weight, ".6g"))


native, extended = (factors(exe) for exe in sys.argv[1:])
wrong = []
for key in sorted(extended):
    if extended[key] != reference(*key):
        raise ValueError(f"GMP/MPFR mismatch at {key}")
    if native[key] != extended[key]:
        wrong.append(key)

if len(wrong) != 944 or wrong[0] != (0, 20):
    raise ValueError(f"Unexpected result for the 64-bit diagnostic ({len(wrong)} differences)")
q = 3 ** 21
product = ((1 << 62) % q) * ((1 << 63) % q)
print(f"At (0, 20) the intermediate product is {product}.")
print(f"64-bit residue {(product % (1 << 64)) % q} gives {native[0, 20]}.")
print(f"Exact residue {product % q} gives {extended[0, 20]}.")
print(f"{len(wrong)} native results differ. All 2,080 extended results agree at printed precision.")
