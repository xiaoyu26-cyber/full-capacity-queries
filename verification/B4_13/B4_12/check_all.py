"""Run from anywhere. --all also executes the B4.7 to B4.11 archive."""
from pathlib import Path
import subprocess
import sys
root=Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit("Remove -O.")
for test in ("degree412","bounds412","sets412"):
    log=subprocess.check_output([sys.executable,"-B",test+".py"],cwd=root)
    assert log.splitlines()==(root/(test+".txt")).read_bytes().splitlines(),test
    print(test,"PASS",flush=True)
if "--all" in sys.argv:
    subprocess.run([sys.executable,"-B","check_all.py"],cwd=root/"B4_11",check=True)
    print("B4.7 through B4.11 PASS")
