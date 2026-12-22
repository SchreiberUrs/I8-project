from B6_freeze_A import W,A,sha256,json
from pathlib import Path
import sys
def run(files):
    path=W/'B6-A-supplement.json'
    obj=json.loads(path.read_bytes()) if path.exists() else {}
    for k in files:
        assert k==Path(k).name and k.startswith('A0010_') and k.endswith('.py')
        q=W/k
        if k in obj:b=q.read_bytes();assert sha256(b).hexdigest()==obj[k]['sha256']
        else:
            b=(A/k).read_bytes()
            if q.exists():assert q.read_bytes()==b
            else:q.write_bytes(b)
            obj[k]=dict(original=str(A/k),sha256=sha256(b).hexdigest(),bytes=len(b))
    path.write_text(json.dumps(obj,indent=2)+'\n');print(len(obj))
if __name__=='__main__':run(sys.argv[1:])

