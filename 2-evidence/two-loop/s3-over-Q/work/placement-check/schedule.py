"""Bounded two-core scheduler with durable batch receipts and immediate unit alerts."""
import json,os,subprocess,sys,time,hashlib
from pathlib import Path
from datetime import datetime,timezone
import numpy as np
ROOT=Path(__file__).resolve().parent
R=ROOT/"receipts";R.mkdir(exist_ok=True)
data=json.loads((ROOT/"sample.json").read_text())
def now():return datetime.now(timezone.utc).isoformat()
def write(path,obj):
    temp=path.with_suffix(".tmp");temp.write_text(json.dumps(obj,indent=2)+"\n");temp.replace(path)
def state(status,progress):
    write(ROOT/"STATE.json",dict(status=status,updated_utc=now(),progress=progress,last_writer="placement-check"))
def unit_check(i):
    u=data["units"][i];f=ROOT.parent/"s3-run-p2"/"results"/"units"/u["file"];receipt=R/f"unit-{i}.json"
    if receipt.exists():return True
    n=len(u["places"]);parts=[(s,min(s+16,n)) for s in range(0,n,16)]
    paths=[R/f"u-{i}-{s}-{e}.json" for s,e in parts]
    if any(not p.exists() for p in paths):return False
    total=np.zeros(262,dtype=np.int64)
    for path,(s,e) in zip(paths,parts):
        rec=json.loads(path.read_text());assert (rec["unit"],rec["start"],rec["stop"],rec["prime"])==(i,s,e,67108837)
        total=(total+np.int64(rec["sums"]))%67108837
    with np.load(f,allow_pickle=False) as z:
        assert z["sums"].shape==(2,262);ref=z["sums"][1].astype(np.int64)
    bad=np.flatnonzero(total!=ref)
    if len(bad):
        r=int(bad[0]);path=ROOT/"outbox"/"ALERT-first-mismatch.md"
        try:
            with path.open("x") as h:h.write(f"# Production unit disagreement\n\n**checked** {f.name}, orientation 2, row {r} (zero-based), prime 67108837. Independent sum {total[r]}, stored sum {ref[r]}. All {n} placements included.\n\n**open** Diagnosis pending.\n")
        except FileExistsError:pass
        raise RuntimeError("MISMATCH")
    write(receipt,dict(unit=u["unit"],file=f.name,placements=n,matched=262,nonzero=int(np.count_nonzero(ref)),file_sha256=hashlib.sha256(f.read_bytes()).hexdigest(),sum_sha256=hashlib.sha256(total.astype("<i8").tobytes()).hexdigest()))
    return True
def inbox_event():
    if (ROOT/"inbox"/"STOP").exists():return "STOP"
    handled=set((ROOT/"handled.txt").read_text().splitlines()) if (ROOT/"handled.txt").exists() else set()
    return next((x.name for x in (ROOT/"inbox").glob("FOLLOWUP-*.md") if x.name not in handled),None)
def main():
    jobs=[]
    n=len(data["placements"])
    # Probe each shape early and alternate the two primes. The first receipt is reusable.
    for k in range(0,40,5):
        for offset in (0,40,80,120,160):
            for p in (67108837,60000011):
                a=offset+k;b=min(a+5,offset+40)
                if a==0 and p==67108837 and (R/"p-67108837-0-1.json").exists():a=1
                jobs.append(("p",p,0,a,b,f"p-{p}-{a}-{b}.json"))
    for p in (67108837,60000011):jobs.append(("p",p,0,200,n,f"p-{p}-200-{n}.json"))
    ujobs=[]
    for i,u in enumerate(data["units"]):
        total=len(u["places"])
        for a in range(0,total,16):
            b=min(a+16,total);ujobs.append(("u",67108837,i,a,b,f"u-{i}-{a}-{b}.json"))
    ordered=[]
    for k in range(max(len(jobs),len(ujobs))):
        if k<len(jobs):ordered.append(jobs[k])
        if k<len(ujobs):ordered.append(ujobs[k])
    jobs=[job for job in ordered if not (R/job[-1]).exists()]
    done=0;active={};budget=12*3600
    cpu0=sum(json.loads(p.read_text()).get("cpu",0) for p in R.glob("*.json"))
    t0=os.times();last=0
    try:
        while jobs or active:
            event=inbox_event()
            if event:raise RuntimeError(event)
            if (ROOT/"outbox"/"ALERT-first-mismatch.md").exists():raise RuntimeError("MISMATCH")
            for core,(proc,job) in list(active.items()):
                ret=proc.poll()
                if ret is None:continue
                if ret:raise RuntimeError(f"batch {job} returned {ret}")
                del active[core];done+=1
            for i in range(len(data["units"])):unit_check(i)
            t=os.times();cpu=cpu0+(t.children_user+t.children_system-t0.children_user-t0.children_system)+t.user+t.system
            # Each child has a 1150 CPU-second hard limit. Reserve capacity for both plus setup.
            if cpu>budget-3000:raise RuntimeError("aggregate CPU guard")
            for core in (0,1):
                if not jobs or core in active:continue
                job=jobs.pop(0);mode,p,i,a,b,name=job
                env=dict(os.environ,I8_PRIME=str(p))
                cmd=["taskset","-c",str(core),sys.executable,"-B",str(ROOT/"compare.py"),mode,str(i),str(a),str(b),str(R/name)]
                active[core]=(subprocess.Popen(cmd,cwd=ROOT,env=env),job)
            if time.monotonic()-last>=40 or not (jobs or active):
                summary=f"checked — {done} additional batches finished, {len(jobs)} queued, {len(active)} running; completed-process accounting {cpu:.1f} CPU-s."
                print(now(),summary,flush=True);state("active",summary);last=time.monotonic()
            if jobs or active:time.sleep(1)
        write(R/"accounting.json",dict(completed_utc=now(),measured_cpu_seconds=cpu,includes="scheduler, completed batch processes, and preexisting receipts; pilots and exploratory interface calls separate"))
        state("active","checked — all numerical batches finished; verifying coverage and preparing signed report.")
    except BaseException as e:
        for proc,_ in active.values():
            if proc.poll() is None:proc.terminate()
        for proc,_ in active.values():proc.wait()
        state("paused" if inbox_event() else "attention","checked — scheduler halted: "+str(e));raise
if __name__=="__main__":main()

