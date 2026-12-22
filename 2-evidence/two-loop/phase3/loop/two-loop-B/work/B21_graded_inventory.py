"""Resolve A22's three complete event inventories by number of occupied Hessian vertices, using exact integer polynomials."""
import argparse
from hashlib import sha256
import os,re,subprocess
from B21_common import AW,TRACK,WORK,controls,record,timing,perf_counter,json
from B21_mixed import CSC
from B19_scratch import scratch

def replace_once(src,old,new):
    assert src.count(old)==1,old
    return src.replace(old,new)

def main(verify):
    controls();tic=perf_counter();path=AW/'A0022Flow.cs';src=path.read_text(encoding='utf-8-sig')
    src='using System.Numerics;\n'+re.sub(r'\blong\b','BigInteger',src)
    # Integer packing evaluates at X=2^64. Every raw Burnside numerator is below 12 times the
    # total number of ungrouped labelled words, far below this radix at nine external legs.
    src=replace_once(src,'checked(u+kv.Value)','(u+(kv.Value<<64))')
    src=replace_once(src,'v[0]=1;return v;','for(int j=1;j<N;j++)v[j]<<=64;v[0]=1;return v;')
    src=replace_once(src,'P[1][1][full]+contacts[1][1][full]','P[1][1][full]+(contacts[1][1][full]<<64)')
    normal='4,-4,0,0,0,-2,-2,-1,1';side='0,0,0,0,0,2,-2,1,-1'
    query=f'bench HHHHHCCSS dressed tight 0 {normal}\nspectator HHHHHCCSS dressed tight 0 {normal} {side}\n'
    with scratch('check-native-') as tmp:
        env={**os.environ,'TMP':str(tmp),'TEMP':str(tmp)};f=tmp/'Graded.cs';f.write_text(src,encoding='utf8');exe=tmp/'Graded.exe'
        subprocess.run([CSC,'/nologo','/optimize+','/platform:x64','/r:System.Numerics.dll','/out:'+str(exe),f],cwd=TRACK,env=env,check=True)
        r=subprocess.run([exe],cwd=TRACK,env=env,input=query,capture_output=True,text=True,check=True).stdout.split()
    assert len(r)==8 and r[0]=='bench' and r[4]=='spectator';radix=1<<64
    rows=[];secondary=[]
    bound=12*sum((m+1)*(m+2)//2*3**(m+3)*(m+2)**9 for m in range(10));assert bound<radix
    for tag,raw in [(0,v) for v in r[1:4]]+[(1,v) for v in r[5:8]]:
        packed=int(raw)
        vals=[]
        for _ in range(10):packed,coeff=divmod(packed,radix);vals.append(coeff)
        assert not packed;(secondary if tag else rows).append(vals)
    totals=list(map(sum,rows));expected=[1369715540,435839835,7476831];assert totals==expected
    bounded=json.loads((WORK/'B21-coupled-mark-inventory.json').read_bytes())['all_one_two_three_mark_grouped_A22_counts']
    assert rows[2][0]==0 and rows[2][1:4]==bounded and sum(rows[2][4:])==7463562
    assert all(v<=w for a,b in zip(secondary,rows) for v,w in zip(a,b))
    measured=[128,48,0]
    assert all(vals[0]>=n for vals,n in zip(rows,measured))
    res=dict(physical_FP_grouped_counts_by_number_of_Hessian_marks=rows,total_inventories=totals,secondary_spectator_counts_by_marks=secondary,secondary_spectator_totals=list(map(sum,secondary)),exact_prequotient_digit_upper_bound=bound,polynomial_radix=radix,unmeasured_ungrouped_zero_mark_counts=[
        rows[0][0]-128,rows[1][0]-48],A22_source_sha256=sha256(path.read_bytes()).hexdigest(),
        purpose='The A22 path recurrence is graded by inserting X for each nonempty Hessian mark; every cubic-end subset continues to have weight one. Its single-mark fixed words and bare subtraction receive the same grading. Polynomial counts are packed into exact BigIntegers. The ungraded original totals and the independent exhaustive one-, two- and three-mark grouped census are reproduced.')
    print(record('graded-inventory',res,verify),rows,flush=True);timing('graded-inventory',dict(wall_seconds=perf_counter()-tic),verify)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)
