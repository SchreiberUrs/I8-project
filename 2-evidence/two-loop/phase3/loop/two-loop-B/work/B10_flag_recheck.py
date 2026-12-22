"""Read the open physical coefficient packet at two independent kinetic rays and at all benchmark Taylor orders."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import gcd,lcm,prod
from pathlib import Path
from struct import unpack
from time import perf_counter
import gzip,json
import numpy as np
from B10_flag_packet import W,ENTRY,source
from B10_canonical_physical import tensor_frame
from B10_neutral_fixture import dot
from B10_canonical_fp import U
from B10_normal_trace import fmpq_mat
from B10_ray_parametrix import K,KAPPA,L,RAY_SCALE
from B10_ray_recheck import poly_mul
def packet(file):
    with gzip.open(file,'rb') as f:
        assert f.read(8)==b'B10FLAG1'
        n,row=unpack('<HH',f.read(4));assert row==0
        while length:=f.read(1):
            blocks=tuple(f.read(int.from_bytes(length,'little')));count,=unpack('<H',f.read(2))
            co=[]
            for j in range(count):
                sig=tuple(f.read(6));nz,=unpack('<I',f.read(4))
                buf=np.frombuffer(f.read(12*nz),dtype=ENTRY)
                co.append((sig,buf['row'].astype(np.int64),buf['col'].astype(np.int64),buf['value'].astype(np.int64)))
            yield n,blocks,co
def angle(k,H,n,T):
    a=Q(dot(k,k),2);b=dot(k,U);ell=k[5:9];hp=[sum(a*b for a,b in zip(h,ell)) for h in H]
    normal=(-1,-2,-3,-5,-1,0,0,0,0,1,0)
    d=Q(dot(k,k))-Q(dot(k,normal)**2,16)+Q(k[-1]**2,3)
    S=fmpq_mat(T.toarray().tolist());v=[((j*47+j*j*3)%17)-8 for j in range(n)]
    v=[int(i) for i in (S*fmpq_mat([[t] for t in v])).entries()]
    return (a,b,ell,hp,d,v,S.inv())
def data(angle,unit,r,m,flags):
    a,b,ell,hp,d,v,T=angle;e=d.denominator
    nonempty=[j for j in range(1,m+1) if not j&~m]
    den={j:d.numerator+2*e*sum(hp[i] for i in range(8) if j>>i&1) for j in nonempty};assert all(den.values())
    # The common multiple clears both each scalar flag denominator and
    # every possible angular coefficient for r<=4. z is one in the finite checks.
    scale=a.denominator**2
    common=scale*unit**r*prod(den.values());sgn=1 if common>0 else -1
    factor=sgn*scale*b**r*e**len(flags)*prod(z for j,z in den.items() if j not in flags)
    return abs(common),factor,(1 if den[m]>0 else -1)
def monomial(a,ell,sig):
    return a**sig[1]*prod(t**x for t,x in zip(ell,sig[2:]))
def closed_packet(spec,H,higher):
    n={'RS':352,'boson':231}[spec];v={'RS':324,'boson':18}[spec];si=int(spec=='RS')
    alt=tuple(higher['ray']);cases=[angle(t,H,n,tensor_frame(t)[si]) for t in (K,alt)]
    orig=json.loads((W/'B10-canonical-inverse.json').read_bytes())['results'][spec]
    jets=json.loads((W/'B10-ray-parametrix.json').read_bytes())['physical_results'][spec]
    subset=sum(1<<j for j in jets['sample_subset']);srow=jets['sample_component'];J=[Q()]*21
    dual=[Q(str(cases[0][-1][srow,j])) for j in range(n)]
    A=defaultdict(dict);C=defaultdict(lambda:[0]*n);den={};count=0
    for nn,blocks,co in packet(W/f'B10-flags-{spec}-0.bin.gz'):
        assert nn==n
        pref=[];m=0
        for block in blocks:
            assert not block&m;m|=block;pref.append(m)
        r=m.bit_count();assert r<=4
        D=[data(c,v,r,m,pref) for c in cases];den[m]=[(w,s) for w,_,s in D]
        store=A[m];array=C[m];ang=[(a,ell,vec) for a,b,ell,hp,d,vec,inv in cases]
        if m==subset:
            sd=[Q(1)];hp=cases[0][3]
            for mask in pref:sd=poly_mul(sd,[KAPPA,2*sum(hp[i] for i in range(8) if mask>>i&1)])
            sn=[Q()]*21
        for sig,rows,cols,vals in co:
            assert sum(sig[1:])<=(1 if spec=='RS' else 2) and sig[0]<=r
            f=[D[j][1]*monomial(a,ell,sig) for j,(a,ell,vv) in enumerate(ang)]
            assert all(z.denominator==1 for z in f)
            x,y=map(int,f)
            rr,cc,zz=rows.tolist(),cols.tolist(),vals.tolist()
            if x:
                for k,j,z in zip(rr,cc,zz):
                    idx=k*n+j;store[idx]=store.get(idx,0)+x*z
            if y:
                v2=cases[1][5]
                for k,j,z in zip(rr,cc,zz):array[k]+=y*z*v2[j]
            if m==subset:
                tin=cases[0][5];scalar=sum(dual[k]*z*tin[j] for k,j,z in zip(rr,cc,zz) if dual[k] and tin[j])
                sn[r+sig[0]]+=Q(cases[0][1]**r,v**r)*monomial(cases[0][0],cases[0][2],sig)*scalar
        if m==subset:
            for d in range(21):
                sn[d]=(sn[d]-sum(sd[j]*sn[d-j] for j in range(1,min(d+1,len(sd)))))/sd[0]
                J[d]+=sn[d]*RAY_SCALE**d
        count+=1
    finite=sha256();sourced=sha256();nz=0;vcounts=[1]+[0]*8
    selected=sorted(m for m,z in C.items() if any(z));back=cases[1][-1]*fmpq_mat([C[m] for m in selected]).transpose()
    # Reference solves enumerate by flux degree, then lexicographic combinations.
    phys={}
    for ix,m in enumerate(selected):
        D0,sg=den[m][1];sg*=(-1 if spec=='boson' else 1)
        w=[Q(str(back[j,ix]))/D0 for j in range(n)]
        t=lcm(*(z.denominator for z in w));vec=[int(z*t) for z in w];g=gcd(*vec)*sg
        phys[m]=(Q(g,t),[z//g for z in vec]);vcounts[m.bit_count()]+=1
    # The independent canonical-inverse hash uses degree first, just as the
    # separate unrotated Fourier-source hash does. Reorder packed finite rows.
    for r in range(1,5):
        for S in combinations(range(8),r):
            m=sum(1<<i for i in S);col=A.get(m,{})
            live={k:z for k,z in col.items() if z}
            if live:
                nz+=len(live)
                D0,sg=den[m][0];g=gcd(*(abs(z) for z in live.values()))*sg;one=sha256()
                for idx,z in sorted(live.items()):
                    i,j=divmod(idx,n);one.update(f'{i},{j}={z//g}\n'.encode())
                finite.update(f'{m} {Q(g,D0)} {one.hexdigest()}\n'.encode())
            if m in phys:
                f,x=phys[m];sourced.update((str(m)+' '+str(f)+' '+','.join(f'{j}={z}' for j,z in enumerate(x) if z)+'\n').encode())
    assert finite.hexdigest()==orig['full_matrix_sha256'],(spec,finite.hexdigest(),orig['full_matrix_sha256'])
    assert vcounts==higher['results'][spec]['counts'] and sourced.hexdigest()==higher['results'][spec]['all_vectors_sha256']
    assert J==list(map(Q,jets['sample_taylor']))
    return dict(complete_flags=count,finite_open_nonzero_entries=nz,original_full_matrix_sha256=finite.hexdigest(),
      independent_second_direction_source_sha256=sourced.hexdigest(),second_direction_nonzero_subsets=vcounts,all_independent_radial_orders=len(J))
def main():
    tick=perf_counter();H,_=source(0);higher=json.loads((W/'B10-fifth-probe.json').read_bytes())['tests'][0]
    assert higher['row']==0
    d={}
    for sp in ('RS','boson'):
        d[sp]=closed_packet(sp,H,higher);print(sp,d[sp]['complete_flags'],d[sp]['finite_open_nonzero_entries'],round(perf_counter()-tick,2),flush=True)
    dst=W/'B10-flag-recheck.json';src=(Path(__file__),W/'B10-flag-packet-0.json',W/'B10_flag_packet.py',W/'B10-canonical-inverse.json',W/'B10-ray-parametrix.json',W/'B10-fifth-probe.json')
    dst.write_text(json.dumps(dict(results=d,inputs={s.name:sha256(s.read_bytes()).hexdigest() for s in src}),indent=2)+'\n',encoding='utf-8')
    print(sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()
