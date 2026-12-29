from pathlib import Path
from subprocess import check_output
import sys
if not __debug__: raise SystemExit("Remove -O")
base=Path(__file__).resolve().parent
for name in ('replay','audit47','matching','cuts','degrees'):
    args=[]
    data=check_output([sys.executable,'-B',name+'.py']+args,cwd=base)
    assert data.splitlines()==(base/(name+'.txt')).read_bytes().splitlines(),name
    print(name,'PASS')
