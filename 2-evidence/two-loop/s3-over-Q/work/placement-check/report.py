"""Verify independent exact receipts, aggregate scope and mutations, then seal the report."""
import hashlib,json,math,os,sys,time
from collections import Counter
from fractions import Fraction
from pathlib import Path
import numpy as np
from independent import ROOT,SHAPES,canonical,exchange,jac,colors
from exact_jobs import read_weights,residues,weight_digest
from rational import functional
from schedule import R,data,write,now,state,inbox_event
from compare import alert
OUT=ROOT/"outbox"
PRIMES=(67108837,60000011)
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def norm(place):return tuple(tuple(x) for x in place)
def scope():
    listed=data["placements"];n=len(listed)
    assert n>=200 and len({(r["si"],norm(r["place"])) for r in listed})==n
    assert Counter(r["si"] for r in listed if r["kind"]=="random")=={i:40 for i in range(5)}
    assert all(canonical(norm(r["place"]))==norm(r["place"]) and jac(r["place"]) for r in listed)
    assert all(all(p%i for i in range(2,math.isqrt(p)+1)) for p in PRIMES)
    assert not (ROOT/"frozen"/"golden_60000011.json").exists()
    assert not (ROOT/"frozen"/"detector_60000011.npz").exists()
    assert all(len(colors(shape,i))==4 for shape in SHAPES for i in range(10))
    anchors=(633600,1140480,1330560,3193344,3991680)
    for si,den in enumerate(anchors):
        example=norm(next(x["place"] for x in listed if x["si"]==si))
        common,moment=functional(example,False)
        measured=Fraction(moment(0),common)
        if measured!=Fraction(1,den):alert("scalar normalization",dict(shape=SHAPES[si],independent=str(measured),written_anchor=f"1/{den}"))
    records={p:{} for p in PRIMES};mutations={}
    for path in R.glob("p-*.json"):
        meta=json.loads(path.read_text());p=meta["prime"]
        qpath=R/"rational-replay"/path.name
        byid={} if not qpath.exists() else {row["index"]:row for row in json.loads(qpath.read_text())["records"]}
        for row in meta["records"]:
            i=row["index"];assert i not in records[p] and row["entries"]==524 and row["work"]==8384
            exactrow=row if row.get("method")=="Q" else byid[i]
            assert exactrow["method"]=="Q"
            if row["sha256"]!=exactrow["sha256"]:alert("receipt replay",dict(index=i,prime=p))
            records[p][i]=row
            if "mutations" in row:mutations[i]=row["mutations"]
    assert set(mutations)=={0,40,80,120,160,200,201}
    assert all(set(rec)==set(range(n)) for rec in records.values())
    for i in range(n):
        v=read_weights(R/f"q-{i}.json");assert len(v)==2 and all(len(row)==262 for row in v)
        for p in PRIMES:
            if weight_digest(residues(v,p))!=records[p][i]["sha256"]:alert("rational reduction receipt",dict(index=i,prime=p))
    changes={name:(sum(m[name]["entries"]>0 for m in mutations.values()),sum(m[name]["entries"] for m in mutations.values())) for name in ("measure","volume","chart","absolute")}
    assert all(entries for placements,entries in changes.values())
    target=[i for i,r in enumerate(listed) if r["kind"]=="targeted"];assert len(target)==2
    l,r=target;left,right=map(lambda i:norm(listed[i]["place"]),target)
    assert canonical(exchange(left))==right and exchange(left)!=right
    ql,qr=[read_weights(R/f"q-{i}.json") for i in target]
    for o in range(2):
        for row in range(262):
            if ql[o][row]!=-qr[1-o][row]:alert("targeted charged exchange",dict(index=l,partner=r,orientation=o+1,row=row))
    unitstats=[]
    for i,u in enumerate(data["units"]):
        parts=u["places"];v=[Fraction() for _ in range(262)]
        for a in range(0,len(parts),16):
            b=min(a+16,len(parts));path=R/f"u-{i}-{a}-{b}.json"
            mod=json.loads(path.read_text())
            q=mod if "rational_sums" in mod else json.loads((R/"rational-replay"/path.name).read_text())
            block=list(map(Fraction,q["rational_sums"]))
            if residues([block],PRIMES[0])[0].tolist()!=mod["sums"]:alert("unit batch reduction",dict(unit=u["unit"],start=a,stop=b))
            v=[x+y for x,y in zip(v,block)]
        f=ROOT.parent/"s3-run-p2"/"results"/"units"/u["file"]
        with np.load(f,allow_pickle=False) as zz:ref=zz["sums"][1]
        vv=residues([v],PRIMES[0])[0]
        bad=np.flatnonzero(vv!=ref)
        if len(bad):
            k=int(bad[0]);alert("exact unit sum",dict(file=f.name,orientation=2,row=k,independent=int(vv[k]),reference=int(ref[k])))
        rec=json.loads((R/f"unit-{i}.json").read_text());assert rec["file_sha256"]==sha(f)
        unitstats.append(rec)
        write(R/f"q-unit-{i}.json",dict(file=f.name,orientation=2,weights=list(map(str,v))))
    return n,records,changes,target,unitstats,mutations
def report():
    assert not inbox_event() and not (OUT/"ALERT-first-mismatch.md").exists()
    f=OUT/"CONVENTIONS-placement-check.md"
    assert (OUT/"COMMIT-CONVENTIONS-placement-check.txt").read_text().strip()==sha(f)+"  "+f.name
    n,records,changes,target,us,mutations=scope()
    shapes=Counter(r["si"] for r in data["placements"])
    exchanged=sum(r["si"]==3 and canonical(exchange(norm(r["place"])))!=exchange(norm(r["place"])) for r in data["placements"])
    nunit=sum(u["placements"] for u in us)
    acct=json.loads((R/"accounting.json").read_text())["measured_cpu_seconds"]
    back=json.loads((R/"backfill-accounting.json").read_text())["cpu_seconds"]
    pilots=sum(json.loads(f.read_text())["cpu"] for pat in ("exact-*.json","packed-*.json","split-*.json") for f in R.glob(pat))
    pilots+=sum(json.loads(l)["cpu"] for l in (ROOT/"pilot.jsonl").read_text().splitlines() if l)
    total=(acct+back+pilots)/3600
    wall_bound=2*(time.time()-(OUT/"PLAN.md").stat().st_mtime)/3600
    assert total<11.5
    labels={"measure":"Multiply the integration measure by x_A","volume":"Omit the path-B volume divisor m_B!","chart":"Negate the chart sign","absolute":"Replace the signed integer Jacobian by its absolute value"}
    z=["# Placement check of the S3 sums","",f"**checked — agree on all {n} placements at both primes and all {len(us)} sampled production units.** The independent evaluator recovered exact rational sums for all 262 rows. Its reductions matched all {n*524*2:,} placement entries at 67108837 and 60000011. Three production units contained {nunit} canonical placements in total. The other two were empty. All {len(us)*262:,} stored orientation-2 unit entries matched at 67108837.","","## Placement and production samples","",f"**checked** Seed 82913061 selected 40 random canonical placements per shape, uniformly within each shape by rejection of zero determinants and duplicates. Two deliberate 355 partners bring the shape counts to {', '.join(str(shapes[i]) for i in range(5))} in order 166, 256, 346, 355, 445. Of the 355 sample, {exchanged} require a change of representative after exchanging charged labels. On the two deliberate partners the opposite-orientation rational weights are negatives on all 262 rows in both directions.","","**checked** Seed 82913062 selected the production files from the lexicographically sorted list. The first draw contained one empty file. Continuing the same generator on remaining files retained another empty unit and supplied a third nonempty unit. All choices preceded inspection of the stored sums. The enumerated placement lists came from the private package’s public placements function.","","| Production file | Canonical placements | Matched orientation-2 rows | Nonzero rows |","|---|---:|---:|---:|"]
    z.extend(f"| {u['file']} | {u['placements']} | {u['matched']} | {u['nonzero']} |" for u in us)
    z+=["","## Independent calculation","","**checked** Independent code enumerates the 13 mixed-edge orientations, builds the BF and J tensors, contracts the three chains, and integrates sparse monomials in the path offsets. A common denominator 4 × 18! × 27!! clears all baseline moments. The code sums the four horizontal axes and all valid colourings separately for each charged orientation. Integer row weights are divided by the common denominator and reduced as fractions before the modular comparison. No package helper contributes a sign, moment, tensor or determinant to these weights.","","**proved** A degree-d monomial in the path mean gives a path factorial denominator (m+d)!. The three path denominators together divide 18! because the three m sum to 10 and the total offset degree is at most eight. The projective Dirichlet exponent totals at most 13, giving odd double factorial at most 27!!. The factor four is the inverse mass. In the inserted-x_A mutation the analogous angular multiple is 29!!.","","**checked** The modular worker originally evaluated early batches by finite-field arithmetic. Exact rational replay covered those batches too. The scalar arbitrary-precision and eight-row integer evaluators agreed as fractions on all 2,620 entries of five placements. The five constant-numerator periods also matched the rational anchors in the Schwinger-moment memo. The frozen single-placement call accepted an empty mucache at both primes. No golden or detector for 60000011 was present or generated.","","## Convention log","","**checked** Zero convention changes after the first comparison. The precomparison commitment still verifies. The change from modular evaluation to batched exact integer moments changed the arithmetic implementation. The frozen README, the Schwinger-moment memo, the twisted status and the two independent theta-test reports supplied the integral and sign conventions. The secondary orientation report §1 supplied explicit charged labels and lifts, and §4 supplied the targeted 355 example. The char0 and unit-audit reports were consulted for context. The expected coefficient and the readout were never used as comparison inputs.","","## Mutation tests","","**checked** All four mutants used the same seven preselected placements at 67108837, one random draw from each shape and both targeted 355 cases. Each comparison covered 524 entries per placement. A positive signed Jacobian is unaffected by the absolute-value mutation, and a zero baseline remains zero under a sign flip.","","| Mutation | Placements detecting it / 7 | Differing entries / 3,668 |","|---|---:|---:|"]
    z.extend(f"| {labels[k]} | {x} | {y:,} |" for k,(x,y) in changes.items())
    z+=["","**checked** The first differing entry for each mutant below uses the zero-based placement index in sample.json and zero-based row.","","| Mutation | Placement | Orientation | Row | Package | Mutant |","|---|---:|---:|---:|---:|---:|"]
    for name in labels:
        i=next(i for i in sorted(mutations) if mutations[i][name]["example"])
        e=mutations[i][name]["example"]
        z.append(f"| {labels[name]} | {i} | {e['orientation']} | {e['row']} | {e['baseline']} | {e['mutant']} |")
    z+=["","## Scope of T1","","**checked** These samples test the package’s complete weight against an independently implemented evaluator, including the signed momentum determinant, Wick parity, chart orientation, all simplex volumes, the angular measure, and the production unit aggregation. The released fixture and the written normalization are shared inputs.","","**open** The unsampled placements and production units, enumeration completeness, conversion to physical units, the CRT proof and the projected class equation remain outside this comparison. The finite sample establishes agreement for the entries listed here. It supplies no exhaustive verification of T1.","","## Resource use and replay","",f"**checked** The completed primary comparison batches, exact replay and timed pilots used {total:.3f} CPU-hours in aggregate ({acct:.1f} s primary, {back:.1f} s replay, {pilots:.1f} s timed pilots). Process startup, compilation, interface probes and interrupted work are additional. On the original run, two logical CPUs times the elapsed wall interval from the initial plan give a conservative ceiling of {wall_bound:.2f} CPU-hours for the numerical work. Numerical subprocesses ran at niceness 19 on the two designated logical CPUs. Each numerical batch had a CPU-time guard of at most 1,150 seconds and each resumed lane a hard lifetime cap of 7,000 CPU-seconds. FOLLOWUP-002 withdrew the earlier pause and single-worker request. The pause lasted from 08:11:51.930153 to 08:14:30.623786 UTC. The two resumed workers set the BLAS, OpenMP, MKL and NumExpr thread counts to one.","","**checked** Replay from this agent folder in WSL with a private frozen copy and the same read-only production directory. The scheduler resumes from existing receipts. For a fresh run use a fresh receipt directory by archiving the old one in the agent folder. The sample manifest records the ordered placements.","","```bash","export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=.","(cd frozen && sha256sum --quiet -c SHA256SUMS)","(cd outbox && sha256sum -c COMMIT-CONVENTIONS-placement-check.txt)","nice -n 19 taskset -c 0 bash build.sh","nice -n 19 taskset -c 0 python3 -B sample.py","nice -n 19 taskset -c 0 python3 -B extend_sample.py","mkdir -p receipts","nice -n 19 taskset -c 0 python3 -B exact_pilot.py 0 40 80 120 160","PLACEMENT_EXACT_LIB=packed.so PLACEMENT_EXACT_TAG=packed nice -n 19 taskset -c 0 python3 -B exact_pilot.py 0 40 80 120 160","nice -n 19 taskset -c 0 python3 -B validate_pilots.py","nice -n 19 taskset -c 0,1 python3 -B lane.py","nice -n 19 taskset -c 0 python3 -B reconcile.py","nice -n 19 taskset -c 0 python3 -B report.py","(cd outbox && sha256sum -c COMMIT-placement-check.txt)","```"]
    files=("sample.json frozen/SHA256SUMS frozen/released_tests.npy outbox/CONVENTIONS-placement-check.md "
           "build.sh independent.py evaluator.c geometry.c exact_geometry.c intmom.c lanes.h rational.py "
           "exact_jobs.py compare.py schedule.py lane.py reconcile.py sample.py extend_sample.py pilot.py exact_pilot.py validate_pilots.py backfill.py report.py").split()
    manifest=OUT/"AUDIT-FILES.sha256"
    manifest.write_text("".join(sha(ROOT/f)+"  "+f+"\n" for f in files))
    z+=["",f"**checked** The input and source manifest has SHA-256 {sha(manifest)}. From the agent folder, verify it with `sha256sum -c outbox/AUDIT-FILES.sha256`. Per-unit receipts record each original production file hash."]
    path=OUT/"REPORT-placement-check.md";path.write_text("\n".join(z)+"\n")
    (OUT/"COMMIT-placement-check.txt").write_text(sha(path)+"  "+path.name+"\n")
    human=dict(placements=n,units=us,mutations=changes,cpu_hours_timed=total,report_sha256=sha(path),targeted=target,changed_355=exchanged)
    write(R/"verified.json",human)
    with (ROOT/"NOTES.md").open("a") as h:h.write(f"\n- **checked** Final coverage verified at {now()}. {n} placements × two primes, five units ({nunit} placements), all four mutations detected. The report and its SHA-256 commitment are in outbox/. Zero post-comparison convention changes.\n")
    state("complete",f"checked — agree on all {n} placements at both primes and {len(us)} units. All four mutations detected. Exact rational replay and report seal verified.")
    print(json.dumps(human,separators=(",",":")))
if __name__=="__main__":report()






