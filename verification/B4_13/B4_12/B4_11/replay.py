"""Run the four historical suites, comparing the exact reference logs."""
from pathlib import Path
from subprocess import check_output
import sys
base=Path(__file__).resolve().parent
for i in range(7,11):
    src=base/('B4_'+str(i))
    if not src.is_dir():src=base.parent/src.name
    jobs={7:['check'],8:['check'],9:['verify','cross','matrix49'],10:['verify']}[i]
    for j,name in enumerate(jobs):
        data=check_output([sys.executable,'-B',name+'.py'],cwd=src)
        log='results.txt' if not j else ('cross-results.txt' if j==1 else 'matrix-results.txt')
        assert data.splitlines()==(src/log).read_bytes().splitlines()
        print(src.name,name,log,'MATCH')
