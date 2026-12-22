"""Exercise the sealed CLI only on fresh synthetic collections in the auditor's folder."""
from fractions import Fraction as Q
from pathlib import Path
from random import Random
import copy,json,os,subprocess,sys,time,resource

a=Path(__file__).resolve().parent
w=a/'four-prime-work'
S=('166','256','346','355','445')
P=[67108859,67108837,67108819,67108777]
R=json.loads((w/'independent.json').read_bytes())
d=R['common_denominator']; B=R['integer_bound']
rng=Random(317041)
numbers=[-B,B,0,-1,1,-B+1,B-1]+[rng.randrange(-B,B+1) for _ in range(255)]
assert len(numbers)==262
evidence={}
paths=[w/f'synthetic-{p}.json' for p in P]
def build(nums):
    docs=[]
    for pos,p in enumerate(P):
        v1=[rng.randrange(1,p) if pos==0 else 0 for _ in nums]
        rows=[[rng.randrange(p) for _ in nums] for _ in range(4)]
        rows.append([(x*pow(d,-1,p)-sum(r[i] for r in rows))%p for i,x in enumerate(nums)])
        docs.append(dict(prime=p,mode='s3',complete=True,package_version='1.1' if pos else '1.0',
                         orientations=[2] if pos else [1,2], per_shape={t:[v1,z] for t,z in zip(S,rows)}))
    return docs
def exercise(tag,docs,ok=False,which=(2,0,3,1)):
    assert not (a/'inbox/STOP').exists()
    for p,doc in zip(paths,docs):
        p.write_text(json.dumps(doc))
    cmd=[sys.executable,'-B',str(a/'four_prime_bound.py'),'--recover',*[str(paths[i]) for i in which]]
    r=subprocess.run(cmd,capture_output=True)
    if ok:
        assert r.returncode==0,r.stderr.decode()
        record=json.loads(r.stdout)
        assert record==dict(orientation=2,denominator=d,numerators=numbers,rational_rows=[str(Q(x,d)) for x in numbers])
        evidence[tag]=dict(exit=0,matched_rows=len(numbers))
    else:
        last=r.stderr.decode().strip().splitlines()[-1]
        assert r.returncode!=0 and ('AssertionError' in last or 'exceeds the certified bound' in last), (tag,last)
        evidence[tag]=dict(exit=r.returncode,last_line=last)
if __name__=='__main__':
    assert os.getpriority(os.PRIO_PROCESS,0)==19 and len(os.sched_getaffinity(0))==1
    good=build(numbers)
    exercise('all_262_reordered',good,True)
    for label,value in [('above_B',B+1),('below_negative_B',-B-1)]:
        bad=list(numbers);bad[0]=value
        exercise(label,build(bad))
    bad=copy.deepcopy(good);bad[1]['complete']=False
    exercise('incomplete',bad)
    bad=copy.deepcopy(good);del bad[3]['per_shape']['346']
    exercise('missing_shape',bad)
    bad=copy.deepcopy(good);bad[2]['per_shape']['256'][0][10]=1
    exercise('nonzero_inactive_orientation',bad)
    exercise('duplicate_prime',good,which=(0,1,2,2))
    for file,doc in zip(paths,good):file.write_text(json.dumps(doc))
    (w/'synthetic-CLI-checks.json').write_text(json.dumps(evidence,indent=2)+'\n')
    print(json.dumps(evidence))
