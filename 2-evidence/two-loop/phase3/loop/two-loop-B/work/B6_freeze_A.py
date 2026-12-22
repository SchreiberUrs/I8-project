"""Freeze the issued A10 evaluator inputs at the same workspace depth for path compatibility."""
from pathlib import Path
from hashlib import sha256
import ast,json,shutil
W=Path(__file__).resolve().parent
A=W.parents[1]/'two-loop-A'/'work'
RECEIPT=W/'B6-A-snapshot.json'
def run():
    if RECEIPT.exists():
        obj=json.loads(RECEIPT.read_bytes())
        for key,row in obj.items():assert sha256((W/key).read_bytes()).hexdigest()==row['sha256']
        return len(obj)
    paths={*A.glob('A0010*.py'),*A.glob('A0010*.json'),A/'A0006_benchmark.py'}
    todo=list(p for p in paths if p.suffix=='.py')
    while todo:
        p=todo.pop()
        for n in ast.walk(ast.parse(p.read_text(encoding='utf-8-sig'))):
            names=[a.name for a in n.names] if isinstance(n,ast.Import) else [n.module or ''] if isinstance(n,ast.ImportFrom) else []
            for name in names:
                q=A/(name.split('.')[0]+'.py')
                if q.is_file() and q not in paths:paths.add(q);todo.append(q)
    obj={}
    for p in sorted(paths):
        q=W/p.name;b=p.read_bytes()
        if q.exists():assert q.read_bytes()==b
        else:q.write_bytes(b)
        obj[p.name]=dict(original=str(p),sha256=sha256(b).hexdigest(),bytes=len(b))
    RECEIPT.write_text(json.dumps(obj,indent=2)+'\n')
    return len(obj)
if __name__=='__main__':print('verified frozen A evaluator files',run())

