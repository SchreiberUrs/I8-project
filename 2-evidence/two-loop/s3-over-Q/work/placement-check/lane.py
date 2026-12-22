"""Two low-priority processes. Each computes its own queue, re-execing between primes."""
import datetime,json,math,os,resource,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parent
R=ROOT/"receipts"
def read(p):return json.loads(p.read_text())
def put(p,v):
    t=p.with_suffix(f".{os.getpid()}.tmp");t.write_text(json.dumps(v,indent=2)+"\n");t.replace(p)
def stamp():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def usage():
    r=resource.getrusage(resource.RUSAGE_SELF)
    return r.ru_utime+r.ru_stime
def inspect_inbox():
    if (ROOT/"inbox"/"STOP").exists():return "STOP"
    known=set((ROOT/"handled.txt").read_text().splitlines())
    return next((p.name for p in (ROOT/"inbox").glob("FOLLOWUP-*.md") if p.name not in known),None)
def primary_jobs():
    n=len(read(ROOT/"sample.json")["placements"])
    # Keep both primes for a sample together so the exact fraction is reusable.
    for k in range(0,40,5):
        for offset in (0,40,80,120,160):
            group=[]
            for p in (67108837,60000011):
                a=offset+k;b=a+5
                if a==0 and p==67108837 and (R/"p-67108837-0-1.json").exists():
                    group.append(("p",p,0,0,1,"p-67108837-0-1.json"));a=1
                group.append(("p",p,0,a,b,f"p-{p}-{a}-{b}.json"))
            yield group
    yield [("p",p,0,200,n,f"p-{p}-200-{n}.json") for p in (67108837,60000011)]
    for i,u in enumerate(read(ROOT/"sample.json")["units"]):
        n=len(u["places"])
        for a in range(0,n,16):
            b=min(n,a+16);yield [("u",67108837,i,a,b,f"u-{i}-{a}-{b}.json")]
def prepare():
    (R/"rational-replay").mkdir(exist_ok=True)
    bags=[[],[]];load=[0,0]
    for group in primary_jobs():
        tasks=[];cost=0
        for mode,p,i,a,b,name in group:
            path=R/name
            if path.exists():
                rec=read(path)
                exact=("rational_sums" in rec) if mode=="u" else all(r.get("method")=="Q" for r in rec["records"])
                if exact:continue
                name="rational-replay/"+name
                if (R/name).exists():continue
            tasks.append([mode,p,i,a,b,name])
            cost+=(b-a)*(4.5 if mode=="u" else 12 if p==67108837 else 6)
        if tasks:
            lane=min(range(2),key=lambda j:load[j]);bags[lane]+=tasks;load[lane]+=cost
    put(R/"lane-plan.json",dict(bags=bags,forecast_seconds=load,created=stamp()))
    print("Remaining bounded batches, including early exact replay",list(map(len,bags)),flush=True)
def state(message,status="active"):
    put(ROOT/"STATE.json",dict(status=status,updated_utc=stamp(),progress="checked — "+message,last_writer="placement-check"))
def advance(lane,childpid):
    event=inspect_inbox()
    if event:state("no new batch, inbox contains "+event,"paused");return 3
    if (ROOT/"outbox"/"ALERT-first-mismatch.md").exists():state("mismatch alert filed","attention");return 2
    jobs=read(R/"lane-plan.json")["bags"][lane]
    for j,job in enumerate(jobs):
        if not (R/job[-1]).exists():
            env=dict(os.environ,I8_PRIME=str(job[1]),PLACEMENT_LANE="1",PLACEMENT_REPLAY=str(int(job[-1].startswith("rational-replay/"))))
            os.execve(sys.executable,[sys.executable,"-B",str(ROOT/"lane.py"),"batch",str(lane),str(childpid),str(j)],env)
    put(R/f"lane-{lane}-done.json",dict(cpu=usage(),ended=stamp(),batches=len(jobs),peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
    if childpid:
        _,status=os.waitpid(childpid,0)
        return os.waitstatus_to_exitcode(status)
    return 0
def batch(lane,childpid,j):
    job=read(R/"lane-plan.json")["bags"][lane][j];mode,p,i,a,b,name=job
    if inspect_inbox():return advance(lane,childpid)
    from compare import run
    from schedule import unit_check
    t=time.process_time()
    run(mode,i,a,b,str(R/name))
    if mode=="u":unit_check(i)
    info=dict(time=stamp(),batch=name,seconds=time.process_time()-t,pid=os.getpid(),nice=os.getpriority(os.PRIO_PROCESS,0),affinity=sorted(os.sched_getaffinity(0)),threads=len(list(Path("/proc/self/task").iterdir())),peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    with (R/f"lane-{lane}-resources.jsonl").open("a") as f:f.write(json.dumps(info,separators=(",",":"))+"\n")
    if j%3==0:state(f"two low-priority single-thread lanes; lane {lane+1} completed its batch {j+1}. Full and partial unit receipts saved.")
    return advance(lane,childpid)
def main():
    if len(sys.argv)==1:
        assert all(os.environ.get(k)=="1" for k in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","NUMEXPR_NUM_THREADS"))
        assert os.getpriority(os.PRIO_PROCESS,0)==19
        if inspect_inbox():raise RuntimeError(inspect_inbox())
        prepare()
        # Hard lifetime CPU guard below two hours for either individual lane.
        resource.setrlimit(resource.RLIMIT_CPU,(6900,7000))
        child=os.fork()
        lane=0 if child else 1
        os.sched_setaffinity(0,{lane})
        return advance(lane,child)
    return batch(*map(int,sys.argv[2:]))
if __name__=="__main__":
    try:sys.exit(main())
    except Exception as e:
        print(type(e).__name__,str(e),flush=True);state(str(e),"attention");sys.exit(2)

