import hashlib,json,sys,time,os
from independent import ROOT,SHAPES
from rational import evaluate_exact
import numpy as np
ids=[int(x) for x in sys.argv[1:]]
manifest=json.loads((ROOT/"sample.json").read_text())
for index in ids:
    item=manifest["placements"][index];pl=tuple(map(tuple,item["place"]));shape=SHAPES[item["si"]]
    t=time.process_time()
    v=evaluate_exact(shape,pl)
    exact_cpu=time.process_time()-t
    hashes={}
    for p in (67108837,60000011):
        residue=np.array([[f.numerator*pow(f.denominator,-1,p)%p for f in row] for row in v],dtype="<i8")
        hashes[str(p)]=hashlib.sha256(residue.tobytes()).hexdigest()
    rec=dict(index=index,cpu=exact_cpu,sha256_mod=hashes,weights=[[str(f) for f in row] for row in v])
    (ROOT/"receipts"/f"{os.environ.get('PLACEMENT_EXACT_TAG','exact')}-{index}.json").write_text(json.dumps(rec,separators=(",",":"))+"\n")
    print(json.dumps(dict(index=index,cpu=exact_cpu,first=str(v[0][0]),sha256_mod=hashes)),flush=True)


