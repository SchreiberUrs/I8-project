"""Finite-field Schwinger geometry replay on the actual two-recoil, sixteen-center upper rule."""
from collections import defaultdict
from itertools import product
from math import prod
from random import Random
from time import perf_counter,process_time
import json
from joint_upper_currents import COST,ULTRA,check_stop,read,Q,pad,hc,wedge
from clebsch_pencil_physical import at,ivec
from bench_b21_join import single_core

PAT=(2,2,1,1,1,1)
def residue(x,p):
    x=Q(x);return x.numerator*pow(x.denominator,-1,p)%p
def dot(x,y):
    return sum(x[i]*y[i+5]+x[i+5]*y[i] for i in range(5))+x[10]*y[10]
def add(x,y):return [a+b for a,b in zip(x,y)]
def routes(ps,kind,number):
    sh=list(range(10));Random(9307+number).shuffle(sh);atleft=sh.pop() if kind==12 else None
    sizes=(3,3,3) if kind==12 else (3,3,4);edges=[];start=0
    for j,(s,t) in enumerate(((1,0),(0,1),(-1,-1))):
        v=list(ps[atleft]) if atleft is not None and j==2 else [0]*11
        edges.append((s,t,v))
        for ix in sh[start:start+sizes[j]]:
            v=add(v,ps[ix]);edges.append((s,t,v))
        start+=sizes[j]
    assert start==len(sh) and len(edges)==kind
    return edges
def geometry(edges,sch,p):
    rows=list(zip(edges,sch));A=sum(z*s*s for (s,t,v),z in rows);B=sum(z*s*t for (s,t,v),z in rows);C=sum(z*t*t for (s,t,v),z in rows)
    u=(A*C-B*B)%p;inv=pow(u,-1,p)
    j=[sum(z*s*v[i] for (s,t,v),z in rows)%p for i in range(11)]
    k=[sum(z*t*v[i] for (s,t,v),z in rows)%p for i in range(11)]
    m=[(-C*x+B*y)*inv%p for x,y in zip(j,k)];n=[(B*x-A*y)*inv%p for x,y in zip(j,k)]
    coef=sum(z*dot(v,v) for (s,t,v),z in rows);f=(u*coef-C*dot(j,j)+2*B*dot(j,k)-A*dot(k,k))%p
    return u,f,m,n,C*inv%p,(-B)*inv%p,A*inv%p
def completion(edges,sch,g,p):
    u,f,m,n,_,_,_=g
    w=list(range(1,12));z=[(i*i-3)%p for i in range(11)]
    left=right=0
    for (s,t,v),a in zip(edges,sch):
        v0=[s*x+t*y+k for x,y,k in zip(w,z,v)];left+=a*dot(v0,v0)
        v1=[s*(x-x0)+t*(y-y0) for x,y,x0,y0 in zip(w,z,m,n)];right+=a*dot(v1,v1)
    assert (u*(left-right)-f)%p==0
def moments(g,probes,p):
    u,f,m,n,c11,c12,c22=g;x,y=probes;half=(p+1)//2
    aa=dot(m,x)%p;bb=dot(n,y)%p
    return [u,f*aa%p,(aa*bb+c12*dot(x,y)*half)%p,(bb*bb+c22*dot(y,y)*half)%p]
def coefficients(cen,rows,rec,prime):
    ps=[];forms=[];levels=[]
    for f,(m,h0) in enumerate(zip(PAT,cen['centered_frequencies'])):
        h=pad(tuple(map(Q,h0)));levels.append(f)
        fs=[wedge(h,hc.form(h[:5],b+(0,))) for b in ((-4,0,2,3),(Q(1,21),0,0,0))]
        ps+=([h]*m);forms.append(fs)
    hard=read(ULTRA/'rank-three-angular-rule.json')['hard_pairs'][rec][0]
    kb,ks,*_=at(Q(0),2*rec,0);ps.extend((kb,ks));hardf=[]
    for k,c in zip((kb,ks),hard):
        c={int(mask):Q(v) for mask,v in c.items()};assert not ivec(k,c)
        hardf.append(wedge(k,c))
    assert all(dot(k,k)==0 for k in ps) and not any(map(sum,zip(*ps)))
    rng=Random(7331+rec);test=[[[rng.randrange(1,prime) for mask in range(2048)] for i in range(10)] for j in range(4)]
    def ev(F,slot,j):return sum(residue(v,prime)*test[j][slot][mask] for mask,v in F.items())%prime
    values=[]
    for r in rows:
        vec=[];q=int(r['numerator'])%prime
        for j in range(4):
            factors=[];n=0
            for i,(m,k) in enumerate(zip(PAT,r['counts'])):
                for mode in [0]*(m-k)+[1]*k:
                    factors.append(ev(forms[i][mode],n,j));n+=1
            factors.extend(ev(F,8+b,j) for b,F in enumerate(hardf));vec.append(q*prod(factors)%prime)
        values.append(vec)
    return [[residue(x,prime) for x in k] for k in ps],values
def main():
    check_stop();single_core();rule=read(COST/'multi-upper-dual-7-24-uniform.json')['variants'][0]
    cs={'old':read(ULTRA/'rank-three-axis-centers.json')['centers'],'new':read(COST/'extended-color-centers.json')['centers']}
    groups=defaultdict(list)
    for r in rule['support']:groups[r['origin'],r['ic']].append(r)
    out=[];checks=0;visited=[0,0];wall=[0.,0.];cpu=[0.,0.];nonzero=0
    for p in (1009,65521):
        den=4*int(rule['denominator'])%p;assert den;probes=([i*i+1 for i in range(11)],[3*i+2 for i in range(11)])
        for (name,i),rows in sorted(groups.items()):
            check_stop();cen=cs[name][i]
            for rec in (0,1):
                ps,vals=coefficients(cen,rows,rec,p);together=[sum(c)%p for c in zip(*vals)]
                for route in range(3):
                    for n in (12,13):
                        edges=routes(ps,n,route);sch=[2+(7*j+3*route)%13 for j in range(n)]
                        direct=0;st=perf_counter();pc=process_time()
                        for v in vals:
                            g=geometry(edges,sch,p);mo=moments(g,probes,p);direct+=sum(x*y for x,y in zip(mo,v))
                        wall[0]+=perf_counter()-st;cpu[0]+=process_time()-pc;visited[0]+=len(vals)
                        st=perf_counter();pc=process_time();g=geometry(edges,sch,p);mo=moments(g,probes,p)
                        shared=sum(x*y for x,y in zip(mo,together))%p
                        wall[1]+=perf_counter()-st;cpu[1]+=process_time()-pc;visited[1]+=1
                        assert direct%p==shared;completion(edges,sch,g,p);checks+=1;nonzero+=bool(shared)
                        out.append([p,name,i,rec,route,n,g[0],g[1],len(rows),shared*pow(den,-1,p)%p])
    assert visited[0]*16==visited[1]*231 and checks==384 and nonzero>370
    z=dict(scope='Exact finite-field Gaussian test moments and fully multilinear external tensor probes at physical strict sites. No full contracted graph or integrated two-loop residue.',rows=out,primes=[1009,65521],completed_squares=checks,nonzero_weighted_readouts=nonzero,
        direct_and_pooled_setup_calls=visited,setup_and_application_wall_s=wall,setup_and_application_process_s=cpu,unit_factor=4)
    check_stop();(COST/'bare-upper-geometry-replay.json').write_text(json.dumps(z,separators=(',',':'))+'\n','ascii')
    print('verified',checks,'nonzero',nonzero,'visits',visited,'wall',wall,'CPU',cpu,flush=True)
if __name__=='__main__':main()
