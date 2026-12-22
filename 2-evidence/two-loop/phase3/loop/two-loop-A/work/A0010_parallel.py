"""Compute separated marked legs of flag 3 without touching the primary
worker's checkpoint. Merge after its process exits, checking every overlap."""
import sys
import A0010_matrix as M
from A0010_chart import install
from A0010_resume import robust
import json
P=M.W/'A0010-3210-all-lower-flag3.json'
S=M.W/'A0010-3210-flag3-marks45.json'
class Sidecar:
    def __truediv__(self,name):
        return S if name==P.name else P.parent/name
def merge():
    M.controls()
    a=json.loads(P.read_bytes());b=json.loads(S.read_bytes())
    for k in a.keys()-{'summary','values'}:assert a[k]==b[k],k
    for k in ('summary','values'):
        for i,v in b[k].items():
            if i in a[k]:
                if k=='values':assert a[k][i]['values']==v['values'] and a[k][i]['direction']==v['direction']
                else:assert a[k][i]==v
            else:a[k][i]=v
    tmp=P.with_suffix('.partial');tmp.write_text(json.dumps(a,separators=(',',':')));robust(tmp,P)
if __name__=='__main__':
    install()
    if sys.argv[1:] and sys.argv[1]=='merge':merge()
    else:M.W=Sidecar();M.run(3,[4,5])

