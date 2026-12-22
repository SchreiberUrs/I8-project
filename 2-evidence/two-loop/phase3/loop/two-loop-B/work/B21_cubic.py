"""One complete ungrouped physical theta family with dressed H-C-RS cubic endpoints and three free lines."""
import argparse
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import gzip
import os
import subprocess
from B21_common import WORK,controls,record,perf_counter,sha256,json
from B21_mixed import CSC,IN,OPEN
from B21_cubic_frames import OUT as FRAMES
from B21_hessian import HS,dual
from B21_integrate import half_gamma,SHORT
from B21_two_switch import periods as grouped
from B21_kernels import save
from B19_scratch import scratch

SHARDS=WORK/'B21-cubic'
def path(h):return SHARDS/('h%02d.txt.gz'%h)


def periods():
    # In three independent massless proper times take alpha_i=s/x_i, sum x_i=1.
    # Conditional moments are <k>=x1 p, <l>=x2 p, C_kk=x1(1-x1)/2s, C_kl=-x1*x2/2s.
    a=F(9,2);base=half_gamma(4)**3/half_gamma(13);div=3*a*(3*a+1)*(3*a+2)
    u=-base*a*a*(2*a+1)/(4*factorial(9)*div);v=base*a*a*(a+1)/(4*factorial(9)*div)
    # Alternatively integrate the tensor bubble on the two boson lines first.
    # Its isotropic C is -B/[4(d-1)]; the q_i q_j piece at d=11 is -11 C.
    p,q=grouped()
    term=SHORT/half_gamma(-5)*F(-1,2*factorial(9))*factorial(9)*half_gamma(5)/half_gamma(15)
    assert (u,v)==(-11*p+term,-11*q)==(-F(1,74264684345280),F(1,135026698809600))
    return u,v


def native(sel,verify):
    controls();tic=perf_counter();SHARDS.mkdir(exist_ok=True)
    need=sel if verify else [h for h in sel if not path(h).is_file()]
    if not need:return
    with scratch('check-native-') as t:
        env={**os.environ,'TEMP':str(t),'TMP':str(t)};exe=t/'B21Cubic.exe'
        src=['B21Mixed.cs','B21Sew.cs','B21Cubic.cs']
        subprocess.run([CSC,'/nologo','/optimize+','/platform:x64','/r:System.Numerics.dll','/main:B21Cubic','/out:'+str(exe),
                       *(WORK/w for w in src)],env=env,cwd=WORK,check=True)
        p=subprocess.Popen([exe,IN,OPEN,FRAMES,t,','.join(map(str,need))],env=env,cwd=WORK,stdout=subprocess.PIPE,text=True)
        seen=[];times={}
        try:
            for line in p.stdout:
                print(line.rstrip(),flush=True)
                if line.startswith('complete cubic metric direction '):
                    z=line.split();h=int(z[4]);seen.append(h);times[h]=float(z[-1][:-1])
                    raw=(t/('h%02d.txt'%h)).read_bytes().replace(b'\r\n',b'\n')
                    assert sum(x.startswith(b's ') for x in raw.splitlines())==128
                    save(path(h),raw,verify)
            assert p.wait()==0 and sorted(seen)==sorted(need)
        finally:
            if p.poll() is None:p.terminate();p.wait()
    if not verify:
        a=SHARDS/('time-'+str(min(need))+'-'+str(max(need))+'.json')
        if not a.exists():
            with a.open('x',encoding='utf8') as f:json.dump(dict(directions=need,native_direction_seconds=times,elapsed_seconds=perf_counter()-tic),f,indent=2,sort_keys=True)


def aggregate(verify):
    allowed=json.loads((WORK/'B21-endpoint-inventory.json').read_bytes())['H_C_RS_cubic_pair_masks']
    ps=json.loads((WORK/'B21-site.json').read_bytes())['momenta'];u,v=periods()
    values=[F() for m in range(128)];by_h=[];dens=[[0]*128 for j in range(2)];dig=[]
    for h in range(67):
        controls();raw=gzip.decompress(path(h).read_bytes());dig.append([h,sha256(raw).hexdigest()])
        metric=F(-2,9) if h==66 else F(2 if HS[h][0]==HS[h][1] else 1)
        total=F()
        for items in raw.splitlines():
            a=items.split()
            if a[0]==b'd' and h!=66:
                j,side,m,n=map(int,a[1:]);dens[side][m]+=n
            if a[0]!=b's':continue
            hh,m,x,y,z,den=map(int,a[1:]);assert hh==h
            p=[ps[7][i]+sum(ps[j][i] for j in range(7) if m>>j&1) for i in range(11)]
            mass=sum(p[i]*p[q] for i,q in enumerate(dual));assert bool(mass)==(m not in (0,127))
            val=metric*mass**9*(u*x+v*(y+z))/(81*den)
            values[m]+=val;total+=val
        by_h.append([h,str(metric),str(total)])
    active={m for m,q in enumerate(values) if q}
    assert active<=set(allowed) and sum(values)
    result=dict(A22_physical_ungrouped_orbits=len(allowed),active_integrals=len(active),full_scalar_periods_over_pi=list(map(str,(u,v))),
        cubic_component_nonzeros_by_leg_and_mask=dens,all_open_positive_and_zero_mask_slots=2*128*66*330*352,
        graviton_contributions=by_h,integral_by_first_spinor_boson_mask=list(map(str,values)),full_Wick_contracted_over_pi=str(sum(values)),
        with_two_Pauli_action_factors_over_pi=str(sum(values)/16),decoded_shard_sha256=dig,
        convention='The two dressed H-C-RS vertices have one external physical gravitino each. Seven distinguishable bosons distribute freely between the endpoints; the three distinct H,C,RS lines are free. The complete de Donder graviton numerator weighs a symmetric coordinate direction against its Witt dual by one off diagonal or two on the diagonal, plus -2/9 times the flat trace. The massless two-loop finite plane tensor is analytic in each transfer; null singleton transfers vanish. An ordered Grassmann-source expansion of -log Z cancels the graph 1/2 between endpoint orders. Moving the external odd parameter through the quantum spinor cancels that common minus; the opposite derivatives on the virtual C and the odd tensor evaluated at minus the incoming external transfer supply two more minuses. The physical RS factor 1/81 is included. Both long Pauli ratios -1/4 are shown separately.')
    print(record('physical-cubic-pair',result,verify),len(allowed),len(active),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--directions',default='all');p.add_argument('--aggregate',action='store_true');p.add_argument('--verify',action='store_true')
    a=p.parse_args();sel=list(range(67)) if a.directions=='all' else sorted(set(map(int,a.directions.split(','))))
    assert min(sel)>=0 and max(sel)<67
    if a.aggregate:aggregate(a.verify)
    else:native(sel,a.verify)
