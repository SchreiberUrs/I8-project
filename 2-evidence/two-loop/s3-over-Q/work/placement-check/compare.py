"""One bounded batch; each reference call is limited to the permitted public interface."""
import argparse,hashlib,json,os,resource,sys,time
from fractions import Fraction
from exact_jobs import placement_values,residues,evaluate_exact
from pathlib import Path
import numpy as np
from independent import ROOT,SHAPES,canonical,evaluate,exchange,jac
P=int(os.environ.get("I8_PRIME","67108837"))
DATA=json.loads((ROOT/"sample.json").read_text())
sys.path.insert(0,str(ROOT/"frozen"))
import i8theta
OUT=ROOT/"outbox"
def check_inbox():
    if (ROOT/"inbox"/"STOP").exists():raise SystemExit("STOP")
    pending=sorted((ROOT/"inbox").glob("FOLLOWUP-*.md"))
    if pending:
        seen=set((ROOT/"handled.txt").read_text().splitlines()) if (ROOT/"handled.txt").exists() else set()
        if any(p.name not in seen for p in pending):raise SystemExit("FOLLOWUP")
def write_json(path,obj):
    t=path.with_suffix(".tmp")
    t.write_text(json.dumps(obj,separators=(",",":"))+"\n");t.replace(path)
def alert(kind,details):
    path=OUT/"ALERT-first-mismatch.md"
    try:
        with path.open("x") as f:
            f.write("# Disagreement in a "+kind+" comparison\n\n**checked** The first differing entry observed by this job is recorded below. Rows are zero-based.\n\n")
            f.write("```json\n"+json.dumps(details,indent=2)+"\n```\n\n**open** Diagnosis pending.\n")
    except FileExistsError:pass
    raise SystemExit("MISMATCH")
def exact_compare(a,b,kind,details):
    assert a.shape==b.shape
    bad=np.argwhere(a!=b)
    if len(bad):
        i,r=map(int,bad[0])
        alert(kind,dict(**details,orientation=i+1 if kind=="placement" else 2,row=r,independent=int(a[i,r]),reference=int(b[i,r]),differing_entries=len(bad)))
def checked_place(index,cache,mutate):
    item=DATA["placements"][index];si=item["si"]
    place=tuple(map(tuple,item["place"]));shape=SHAPES[si]
    assert canonical(place)==place
    v=residues(placement_values(index,shape,place),P)
    reference,work=i8theta.s3_placement(shape,place,cache)
    ref=np.array(reference,dtype=np.int64)
    exact_compare(v,ref,"placement",dict(index=index,shape=shape,place=place,prime=P))
    record=dict(index=index,si=si,method='Q',work=int(work),entries=v.size,nonzero=int(np.count_nonzero(v)),sha256=hashlib.sha256(v.astype("<i8").tobytes()).hexdigest())
    if mutate:
        changes=dict(measure=evaluate(shape,place,P,measure=True))
        for k in ("volume","chart","absolute"):changes[k]=evaluate(shape,place,P,mutation=k)
        record["mutations"]={}
        for name,m in changes.items():
            bad=np.argwhere(m!=ref);ex=None
            if len(bad):
                i,r=map(int,bad[0]);ex=dict(orientation=i+1,row=r,baseline=int(ref[i,r]),mutant=int(m[i,r]))
            record["mutations"][name]=dict(entries=len(bad),example=ex)
    return record
def run(mode,which,start,stop,output):
    if os.environ.get("PLACEMENT_LANE")=="1":
        cumulative=time.process_time()
        resource.setrlimit(resource.RLIMIT_CPU,(min(6900,int(cumulative)+1100),7000))
    else:
        resource.setrlimit(resource.RLIMIT_CPU,(1100,1150))
    check_inbox();t=time.process_time()
    if mode=="p":
        cache={};records=[]
        for index in range(start,stop):
            check_inbox()
            if (OUT/"ALERT-first-mismatch.md").exists():raise SystemExit("MISMATCH")
            # All four alterations on the same seven preselected placements.
            mutate=os.environ.get("PLACEMENT_REPLAY")!="1" and P==67108837 and index in (0,40,80,120,160,200,201)
            records.append(checked_place(index,cache,mutate))
        result=dict(mode=mode,prime=P,records=records)
    else:
        u=DATA["units"][which];si=u["unit"][0];qsum=[Fraction(0) for _ in range(262)]
        for pl in u["places"][start:stop]:
            check_inbox()
            if (OUT/"ALERT-first-mismatch.md").exists():raise SystemExit("MISMATCH")
            values=evaluate_exact(SHAPES[si],tuple(map(tuple,pl)),vectors=(9,))[0]
            qsum=[a+b for a,b in zip(qsum,values)]
        result=dict(mode=mode,unit=which,start=start,stop=stop,sums=residues([qsum],P)[0].tolist(),rational_sums=list(map(str,qsum)),prime=P)
    result["cpu"]=time.process_time()-t
    write_json(Path(output),result)
if __name__=="__main__":
    try:run(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),sys.argv[5])
    except Exception as exc:
        # Do not expose any source line of the black box in a traceback.
        print(type(exc).__name__,str(exc),flush=True);sys.exit(2)



