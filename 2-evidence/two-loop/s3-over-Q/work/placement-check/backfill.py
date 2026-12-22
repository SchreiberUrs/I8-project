"""Replay batches originally completed in the finite field through exact fractions."""
import json,os,subprocess,sys,time
from pathlib import Path
from fractions import Fraction
import numpy as np
from schedule import ROOT,R,data,inbox_event,state,write,now
from independent import SHAPES
from exact_jobs import read_weights,residues
def tasks():
    directory=R/"rational-replay";directory.mkdir(exist_ok=True)
    jobs=[]
    for f in sorted(R.glob("p-*.json")):
        obj=json.loads(f.read_text())
        if all(row.get("method")=="Q" for row in obj["records"]):continue
        target=directory/f.name
        if not target.exists():
            ix=[row["index"] for row in obj["records"]]
            jobs.append(("p",obj["prime"],0,min(ix),max(ix)+1,target))
    for f in sorted(R.glob("u-*.json")):
        obj=json.loads(f.read_text())
        if "rational_sums" in obj:continue
        target=directory/f.name
        if not target.exists():jobs.append(("u",67108837,obj["unit"],obj["start"],obj["stop"],target))
    return jobs
def main():
    jobs=tasks();pending=list(jobs);active={};t0=os.times()
    print("rational replay batches",len(jobs),flush=True)
    last=0
    try:
        while pending or active:
            if inbox_event():raise RuntimeError(inbox_event())
            if (ROOT/"outbox"/"ALERT-first-mismatch.md").exists():raise RuntimeError("MISMATCH")
            for core,proc in list(active.items()):
                if proc.poll() is None:continue
                if proc.returncode:raise RuntimeError(f"batch returned {proc.returncode}")
                del active[core]
            for core in (0,1):
                if not pending or core in active:continue
                mode,p,i,a,b,target=pending.pop(0)
                env=dict(os.environ,I8_PRIME=str(p),PLACEMENT_REPLAY="1")
                args=["taskset","-c",str(core),sys.executable,"-B","compare.py",mode,str(i),str(a),str(b),str(target)]
                active[core]=subprocess.Popen(args,env=env,cwd=ROOT)
            if time.monotonic()-last>45:
                state("active",f"checked — primary comparisons finished. {len(pending)} exact replay batches queued, {len(active)} running.");last=time.monotonic()
            if pending or active:time.sleep(1)
    finally:
        for proc in active.values():
            if proc.poll() is None:proc.terminate()
        for proc in active.values():proc.wait()
    t=os.times();used=sum(t[:4])-sum(t0[:4])
    write(R/"backfill-accounting.json",dict(completed_utc=now(),batches=len(jobs),cpu_seconds=used))
if __name__=="__main__":main()

