"""Use --all to include the B4.7 through B4.12 archive."""
from pathlib import Path
from subprocess import check_output,run
import sys
if not __debug__: raise SystemExit("Remove -O")
root=Path(__file__).resolve().parent
for name in ("arithmetic","repair","seven"):
    data=check_output([sys.executable,"-B",name+".py"],cwd=root)
    expected=(root/(name+".txt")).read_bytes()
    assert data.splitlines()==expected.splitlines(),name
    print(name,"PASS",flush=True)
if "--all" in sys.argv:
    run([sys.executable,"-B","check_all.py","--all"],cwd=root/"B4_12",check=True)
    print("B4.7 through B4.13 PASS")
