"""Assemble every momentum coefficient of the 66 by 66 Einstein Hessian, and compare fresh Euler variations."""
import argparse
import os
import subprocess
from B21_common import WORK,controls,record,timing,perf_counter,json
from B21_mixed import CSC,IN,payload
from B21_boson_inputs import OUT as INPUT
from B21_hessian import base,linear,convert,metric_column,HS,Z
from B21_cartesian_check import read_chosen
from B19_scratch import scratch
from flint import fmpq

OPEN=WORK/'B21-full-HH.bin.gz'


def independently(path):
    selected=(0,1,3,17,32,65,94,97,125,127)
    mats=read_chosen(path,[66]*(128*78),{78*m+j for m in selected for j in range(78)})
    bg=base();hold=[]
    for num,m in enumerate(selected):
        controls()
        k=[((i*7+5*num+2)%9)-4 for i in range(11)] if num%4 else [0]*11
        h=Z+Z;vec=[]
        for j,(a,b) in enumerate(HS):
            z=((j*11+num*5)%13-6) if j%3!=1 else 0
            h[a,b]=h[b,a]=z;vec.append(z)
        expect=[fmpq(0) for i in range(66)]
        for j,co in enumerate([1,*k,*(k[a]*k[b] for a,b in HS)]):
            if not co:continue
            den,rows=mats[78*m+j]
            for i,row in enumerate(rows):expect[i]+=fmpq(co*sum(z*vec[b] for b,z in row.items()),den)
        rr,jj=linear(bg,k,h,{},m)
        got=convert(rr[m],jj[m])[:66]
        assert got==expect,(m,[(i,str(a),str(b)) for i,(a,b) in enumerate(zip(got,expect)) if a!=b][:4])
        hold.append([m,k,sum(bool(z) for z in got),[[i,str(z)] for i,z in enumerate(got) if z][:2]])
    return hold


def main(verify):
    tic=perf_counter();controls()
    with scratch('check-native-') as t:
        exe=t/'B21Boson.exe';out=t/'hh.gz';st=t/'stats.txt';env={**os.environ,'TEMP':str(t),'TMP':str(t)}
        subprocess.run([CSC,'/nologo','/optimize+','/platform:x64','/r:System.Numerics.dll','/main:B21Boson','/out:'+str(exe),
                       WORK/'B21Mixed.cs',WORK/'B21Sew.cs',WORK/'B21Boson.cs'],env=env,cwd=WORK,check=True)
        t1=perf_counter();subprocess.run([exe,IN,INPUT,out,st],env=env,cwd=WORK,check=True);t2=perf_counter()
        hold=independently(out);h,n=payload(out)
        if verify or OPEN.is_file():assert payload(OPEN)==(h,n)
        else:out.replace(OPEN)
        counts=[list(map(int,z.split())) for z in st.read_bytes().splitlines()]
    assert [x[0] for x in counts]==list(range(128))
    res=dict(raw_SHA256=h,uncompressed_bytes=n,positive_mask_nonzero_totals=[sum(r[j] for r in counts[1:]) for j in (1,2,3)],
        full_seven_constant_linear_quadratic=counts[-1][1:4],by_mask_constant_linear_quadratic_and_by_direction=counts,
        independent_full_Euler_probe_vectors=hold,
        description='Complete lower-coordinate momentum polynomial HH_m(k)=C_m+sum L^a_m k_a+sum_{a<=b} P^{ab}_m k_a k_b, including action density, Einstein trace and all algebraic flux and curvature effects. For rank-one test and input metrics aa and bb the principal quadratic form is -V/2 times det Gram_U(a,b,k). Polarizing gives every index from V wedge^3 U. Covariantizing its two derivatives gives all slopes through the Levi-Civita action on both covariant field slots and the derivative index. The constant is fixed by the complete routed Cartesian Hessian at K. Reverse routing is polynomially checked on every entry and independent fresh Euler variations include zero and generic curved momenta.')
    print(record('full-HH',res,verify),res['positive_mask_nonzero_totals'],flush=True)
    timing('full-HH',dict(compile_seconds=t1-tic,native_expansion_and_reverse_checks_seconds=t2-t1,
        fresh_variations_hashing_seconds=perf_counter()-t2,wall_seconds=perf_counter()-tic),verify)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)
