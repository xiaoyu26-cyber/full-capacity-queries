"""Reproduce the computational claims shipped with this preprint."""
from pathlib import Path
from subprocess import run, check_output
import sys
from itertools import product
if not __debug__ or sys.version_info < (3, 10):
    raise SystemExit("Use Python 3.10 or later without -O.")
base = Path(__file__).resolve().parent / "verification"

def replay(directory, program, expected):
    data = check_output([sys.executable, "-B", program], cwd=directory)
    if data.splitlines() != (directory/expected).read_bytes().splitlines():
        print(data.decode(errors="replace"))
        raise SystemExit(f"Unexpected output for {directory.name}/{program}")
    print(f"{directory.name}/{program} matches {expected}", flush=True)

# Recompute the five round minima independently from all compositions.
def costs(q):
    if not q:
        yield 0, 0
    for p in range(1, q+1):
        for b, c in costs(q-p):
            yield b+1, c+(2**(q-p))*((p-1)*2**p+1)

paths=list(costs(5))
assert len(paths)==16
assert [min(c for n,c in paths if n==b) for b in range(1,6)] == [129,57,41,33,31]

# Check the seven-source illustration directly, including the exceptional code.
def seven(bits):
    a,b,c,d=bits[:4]
    high=max([i+1 for i in range(4,7) if bits[i]] or [0])
    if high:
        return high
    return (c or (a and not d)) + 2*((c and not a) or (not c and b)) + 4*(not c and not b and d)

table={u:seven(u) for u in product((0,1),repeat=7)}
for u,t in table.items():
    if t==3:
        assert u[0]^u[2]
    elif t:
        assert u[t-1]
    else:
        assert not any(u)
ignored=[]
for mask in (1,2,4):
    ignored.append([j+1 for j in range(7) if all(
        not ((v^table[u[:j]+(1-u[j],)+u[j+1:]])&mask) for u,v in table.items())])
assert ignored==[[2],[4],[1]]
print("Schedules and seven-source example PASS",flush=True)
replay(base/"B4_6","verify.py","results.txt")

run([sys.executable,"-B","check_all.py","--all"],cwd=base/"B4_13",check=True)
run([sys.executable,"-B","independent.py"],cwd=base,check=True)
print("Full capacity checks PASS")
