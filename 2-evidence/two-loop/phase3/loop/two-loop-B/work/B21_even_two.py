"""Integrate all remaining one- and two-insertion grouped words on the limiting physical product."""
import argparse
from fractions import Fraction as F
from functools import cache
from io import BytesIO
from math import lcm
import os
import subprocess
from struct import Struct
from B21_common import WORK,controls,record,timing,perf_counter,sha256,json
from B21_hessian import HS,dual
from B21_mixed import IN,CSC
from B21_mixed_inputs import integer,INT
from B21_form import OPEN as PURE
from B21_pair_form import OPEN as PAIR
from B21_even_periods import moment
from B21_kernels import save
from B19_scratch import scratch

OUT=WORK/'B21-even-two-traces.txt.gz'
AXES=[(dual[i],) for i in range(11)]+[tuple(dual[i] for i in axes) for axes in HS]

def weights():
    ps=json.loads((WORK/'B21-site.json').read_bytes())['momenta'];f=BytesIO()
    for m in range(128):
        controls();p=tuple(ps[7][i]+ps[8][i]+sum(ps[j][i] for j in range(7) if m>>j&1) for i in range(11))
        f.write(Struct('<11i').pack(*(p[i] for i in dual)))
        @cache
        def calc(ids):return moment(ids,p)
        for n in (11,77):
            terms=[]
            if m.bit_count()<6:
                for a in range(n):
                    for b in range(n):
                        v=calc(tuple(sorted(AXES[a]+AXES[b])))
                        if v:terms.append((a,b,v*(-1)**len(AXES[b])))
            den=lcm(*(v.denominator for a,b,v in terms));integer(f,den);f.write(INT.pack(len(terms)))
            for a,b,v in terms:f.write(Struct('<ii').pack(a,b));integer(f,v*den)
    return f.getvalue()

def main(verify):
    controls();tic=perf_counter();raw=weights();t0=perf_counter()
    with scratch('check-native-') as t:
        env={**os.environ,'TEMP':str(t),'TMP':str(t)};exe=t/'B21Even.exe';inp=t/'weight.gz';out=t/'out.txt';save(inp,raw,False)
        subprocess.run([CSC,'/nologo','/optimize+','/platform:x64','/r:System.Numerics.dll','/main:B21Even','/out:'+str(exe),
            *(WORK/n for n in ('B21Mixed.cs','B21Sew.cs','B21Even.cs'))],env=env,cwd=WORK,check=True)
        t1=perf_counter();subprocess.run([exe,IN,PURE,PAIR,inp,out],env=env,cwd=WORK,check=True)
        data=out.read_bytes().replace(b'\r\n',b'\n');save(OUT,data,verify)
    inventory=json.loads((WORK/'B21-even-mark-inventory.json').read_bytes());allowed={tuple(q) for q in inventory['two_marks_even']}
    vals=[[F(),F()] for m in range(128)];active=[0,0];samples=[];tracecount=[0,0]
    for line in data.splitlines():
        z=line.split();p=list(map(int,z[1:]))
        if z[0]==b'q':samples.append(p);continue
        m,f,n,x,d=p;tracecount[f]+=n
        q=F(640*x,3*d);vals[m][f]=q
        if q:
            assert (m,f) in allowed,(m,f,q)
            active[f]+=1
    totals=[sum(v[f] for v in vals) for f in (0,1)]
    assert all(active) and all(totals)
    inv2=json.loads((WORK/'B21-subrow-inventory.json').read_bytes())
    spins=json.loads((WORK/'B21-two-switch-integral.json').read_bytes())
    res=dict(complete_one_mark_orbits=inventory['single_full_form_contact'],one_mark_signed_value_over_pi='0',
        retained_two_even_H_and_C_orbits=[sum(f==j for m,f in allowed) for j in (0,1)],
        nonzero_two_even_H_and_C=active,per_pair_boson_mask_signed_over_pi=[[str(q) for q in row] for row in vals],
        complete_two_mark_retained_orbits=len(allowed)+inv2['two_switch_orbits'],
        complete_two_mark_nonzero_integrals=sum(active)+spins['nonzero_integrated_allocations'],
        one_and_two_mark_signed_total_over_pi=str(sum(totals)+F(spins['full_action_and_theta_over_pi'])),
        even_branch_signed_sums_over_pi=list(map(str,totals)),nonzero_integrated_tensor_coefficients=tracecount,
        raw_Cartesian_block_holdouts=samples,period_weights_payload_SHA256=sha256(raw).hexdigest(),trace_payload_SHA256=sha256(data).hexdigest(),
        definition='All grouped short form self-energy words whose long line has at most two positive marks. The single contact carries zero total momentum and is scaleless. For two marks, parity requires either one gravitino at each C-S switch (separate receipt) or both at one of two even marks. The latter have exactly two possible intermediate species, H and C. The source with the paired spinors includes all stationary trees and explicit Pauli variations. The polynomial contractions use variational reciprocity, the de Donder and three-form inverse metrics, and the independent shared beta/sphere periods. The signed universal short coefficient -1280/3 times the standard theta factor -1/12 and six labelled placements gives +640/3. Full paired CC quadratic, linear, and constant routing-transpose identities and the CH constant/slope identity pass for all 128 masks.')
    print(record('all-one-two-marks',res,verify),len(allowed),active,flush=True)
    timing('all-one-two-marks',dict(moment_preparation_seconds=t0-tic,native_and_assembly_seconds=perf_counter()-t1,wall_seconds=perf_counter()-tic),verify)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)

