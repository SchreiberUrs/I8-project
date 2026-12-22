"""Independent integer reachability of all three physical path species and explicit two-loop graph quotients."""
import argparse,gzip
from collections import Counter,defaultdict
from functools import cache
from itertools import combinations,combinations_with_replacement,product
from struct import Struct
from B21_common import WORK,controls,record,timing,perf_counter,json,sha256
from B21_coordinate_paths import INC,PROP,WORDS
from B21_compiled_site import WORDS as PREVIOUS,RULES
from B21_spectator import parse
from B21_path_tables import path
from B21_kernels import save
def read(s):return json.loads((WORK/('B21-'+s+'.json')).read_bytes())
def subsets(m):
    a=[];s=m
    while True:
        a.append(s)
        if not s:break
        s=(s-1)&m
    return a
S=[subsets(m) for m in range(512)]
N=(66,165,352);ALL=[(1<<n)-1 for n in N]
def tables(i):
    out={s:{} for s in 'dpfcg'}
    for row in gzip.decompress(path(i).read_bytes()).splitlines():
        k,*z=row.split();k=k.decode();v=list(map(int,z));out[k][tuple(v[:-512])]=v[-512:]
    return (out[s] for s in 'dpfcg')
def weights():
    def vec(i,k):return 2*((i==k)-(i==k+5))
    def s(i,k):return 1-2*(i>>k&1)
    coords=[[],[],[]]
    for f,slots in [(0,combinations_with_replacement(range(11),2)),(1,combinations(range(11),3))]:
        for v in slots:coords[f].append(tuple(-sum(vec(i,k) for i in v) for k in (4,2)))
    for i in range(352):coords[2].append(tuple(vec(i//32,k)+s(i%32,k) for k in (4,2)))
    ext=read('site')['twice_charges'];q=[tuple(sum(w[k] for j,w in enumerate(ext) if m>>j&1) for k in range(2)) for m in range(512)]
    return coords,q
I=Struct('<i')
def inputs(d):
    co,q=weights();prop=[];at=0;raw=gzip.decompress(PROP.read_bytes())
    for n in N:
        row=[]
        for j in range(n):
            k=I.unpack_from(raw,at)[0];at+=4;r=sum(1<<I.unpack_from(raw,at+i*4)[0] for i in range(k));at+=4*k;row.append(r)
        prop.append(row)
    assert at==len(raw);rules={}
    for line in gzip.decompress(RULES.read_bytes()).splitlines():
        if not line.startswith(b'1 '):continue
        _,m,a,b,mx,bits=map(int,line.split());rules[m,a,b]=rules[m,b,a]=bits
    def leg(m,a,b,x,y):
        l=q[m][0]+x[0]+y[0];r=q[m][1]+x[1]+y[1];v=d[a,b][m]
        if l%2 or r%2 or abs(l)+abs(r)>2*v:return False
        bits=rules.get((m,a,b))
        return bits is None or (abs(l)<=4 and abs(r)<=4 and bool(bits>>((l//2+2)*5+r//2+2)&1))
    raw=gzip.decompress(INC.read_bytes());at=0;edges={};look={}
    def add(m,a,b,pre):
        groups=defaultdict(int)
        for i,out in enumerate(pre):
            if out:groups[out]|=1<<i
        if not groups:return
        fast=tuple((key,mask) for key,mask in groups.items())
        @cache
        def func(v):
            result=0
            for z,idx in fast:
                if v&idx:result|=z
            return result
        edges[m,a,b]=func
    while at<len(raw):
        m,a,b,n=Struct('<4i').unpack_from(raw,at);at+=16
        if d[a,b][m]<0:
            assert d[b,a][m]<0;at+=4*n;continue
        lookup={(x,y):leg(m,a,b,x,y) for x in set(co[a]) for y in set(co[b])}
        fw=[0]*N[a];bw=[0]*N[b]
        for i in range(n):
            k=I.unpack_from(raw,at)[0];at+=4;j,z=divmod(k,512)
            if lookup[co[a][j],co[b][z]]:
                fw[j]|=prop[b][z]
                if a!=b:bw[z]|=prop[a][j]
        la=(m,a,b);look[la]=1;add(m,a,b,fw)
        if a!=b:look[m,b,a]=1;add(m,b,a,bw)
    assert at==len(raw)
    for (a,b),degrees in d.items():
        for m,deg in enumerate(degrees):
            if deg<0 or (m,a,b) in look:continue
            by={}
            for x in set(co[a]):
                v=0
                for j,y in enumerate(co[b]):
                    if leg(m,a,b,x,y):v|=prop[b][j]
                by[x]=v
            add(m,a,b,[by[x] for x in co[a]])
    return edges

def paths(edges,null=-1):
    result={(a,b):[0]*512 for a in range(3) for b in range(3)}
    nxt=defaultdict(list)
    for (s,a,b),e in edges.items():
        if null<0 or s in (511,null,511^null):nxt[a,s].append((b,e))
    for a in range(3):
        controls();state={(0,a):{ALL[a]:1}}
        for m in range(512):
            for f in range(3):
                vs=state.pop((m,f),None)
                if not vs:continue
                result[a,f][m]=sum(vs.values())
                for s in S[511^m][:-1]:
                    for b,e in nxt.get((f,s),()):
                        key=(m|s,b);out=state.get(key)
                        for v,n in vs.items():
                            z=e(v)
                            if z:
                                if out is None:out={};state[key]=out
                                out[z]=out.get(z,0)+n
    return result

def con(a,b):
    l=[(i,v) for i,v in enumerate(a) if v];r=[(i,v) for i,v in enumerate(b) if v];o=[0]*512
    if len(l)*len(r)<9500:
        for i,x in l:
            for j,y in r:
                if not i&j:o[i|j]+=x*y
    else:
        for i,x in l:
            for j in S[511^i]:
                if b[j]:o[i|j]+=x*b[j]
    return o
def top(a,b):return sum(x*y for x,y in zip(a,reversed(b)))
def total(A,P,F,g,fp):
    T=A
    for slot,n in enumerate([3,g,g]):
        V={}
        for key in A:
            z=[0]*512;dest=key[slot]
            for j in range(n):
                ix=list(key);ix[slot]=j;x=T[tuple(ix)]
                y=P[j,dest] if slot==0 or not fp else F[dest,j] if slot==1 else F[j,dest]
                s=con(x,y);z=[a+b for a,b in zip(z,s)]
            V[key]=z
        T=V
    return sum(top(z,A[(a,c,b) if fp else (a,b,c)]) for (a,b,c),z in T.items())
def count(P,F,C,G,contact):
    p=total(C,P,F,3,False);f=total(G,P,F,2,True);tr=cy=rv=both=fg=0
    flat={a:[1]+list(contact[a][1:]) for a in range(3)}
    for a in range(3):
        cy+=top(C[a,a,a],C[a,a,a])
        for b in range(3):
            if C[a,a,b][0]:both+=flat[b][511]
            for c in range(3):
                tr+=top(con(C[a,a,b],P[b,c]),C[a,a,c])
                if C[a,b,c][0]:rv+=top(con(flat[a],flat[b]),flat[c])
        for b in range(2):
            if G[a,b,b][0]:fg+=flat[a][511]
    bare=P[1,1][511]+contact[1][511];p+=3*tr+2*cy+rv+3*both-18*bare;f+=fg-bare
    assert p%12==f%2==bare%2==0 and min(p,f,bare)>=0
    return [p//12,f//2,bare//2]

def words(edges,verify):
    def word(f,z):
        v=ALL[f[0]]
        for a,b,m in zip(f,f[1:],z):
            op=edges.get((m,a,b))
            if op is None or not (v:=op(v)):return False
        return True
    def both(f,z):
        a=word(f,z);assert a==word(list(reversed(f)),list(reversed(z)));return a
    lines=[];by=Counter();keeper=(4,5)
    for line in gzip.decompress(PREVIOUS.read_bytes()).splitlines():
        a=list(map(int,line.split()));kind=a[0]
        if kind==11:continue
        if not a[-1] or kind in keeper:lines.append(line);continue
        z=a[1:-1]
        if kind==2:
            m,=z;f=[1,2,1];s=[128|m,256|(127^m)]
        elif kind==7:f=[1,1];s=[511]
        elif kind==6:
            m,h=z;f=[1,h,1];s=[384|m,127^m]
        elif kind in (8,9):
            m,u,r=z[:3];h,k=(1,1) if kind==8 else z[3:];f=[1,h,k,1];v=127^m^u;s=[384|m,u,v] if r==0 else [u,384|m,v]
        elif kind in (3,10):
            v,m,r=z;a0=128|m;b0=256|(127^v^m)
            if kind==10:
                f=[1,0,2,1] if r==0 else [1,2,0,1];s=[v,a0,b0] if r==0 else [a0,b0,v]
            else:
                f=([1,1,2,1],[1,2,1,1],[1,2,2,1])[r];s=([v,a0,b0],[a0,b0,v],[a0,v,b0])[r]
        else:raise ValueError(kind)
        a[-1]=int(both(f,s));by[len(s)]+=a[-1];lines.append(' '.join(map(str,a)).encode())
    b=[by[i] for i in range(1,4)];lines.append(('11 '+' '.join(map(str,b))).encode())
    raw=b'\n'.join(lines)+b'\n';save(WORDS,raw,verify);tab,_=parse(raw);return raw,tab,b

def main(verify):
    controls();t=perf_counter();d,p,f,c,g=tables(-1);edges=inputs(d);mid=perf_counter();q=paths(edges);qtime=perf_counter()
    assert all(a<=b for k in q for a,b in zip(q[k],p[k]))
    historical=read('measured-site-inventory')['physical_FP_grouped_totals'];new=count(q,f,c,g,{a:[int((m,a,a) in edges) for m in range(512)] for a in range(3)})
    old=count(p,f,c,g,{a:[int(v>=0) for v in d[a,a]] for a in range(3)});assert old==historical and all(0<x<=y for x,y in zip(new,old))
    allm=[0,*[1<<i for i in range(9)]];null=[]
    for m in allm:
        controls();dd,pp,ff,cc,gg=tables(m);qq=paths(edges,m)
        assert all(a<=b for k in qq for a,b in zip(qq[k],pp[k]))
        null.append(count(qq,ff,cc,gg,{a:[int((s,a,a) in edges and s in (m,511^m,511)) for s in range(512)] for a in range(3)}))
    nz=[sum(r[i] for r in null[1:])-8*null[0][i] for i in range(3)]
    raw,tab,b=words(edges,verify);split=Counter((r,f,g) for m,u,r,f,g in tab[9])
    proven=read('null-channels');nr=proven['after_complete_local_operator_screen'];assert all(0<=a<=b for a,b in zip(nz,nr['total_scaleless']))
    hcc=read('HCC-Cartesian-check')['original_two_axis_measured_HCC_masks'][-1];nulls=set(proven['all_null_subset_masks'])
    ho=[m for m in hcc if 384|m in nulls];assert not set(ho)&set(read('physical-HCC-cubic-pair')['active_paired_boson_masks'])
    ov=list(nr['intersection_with_explicitly_timed_families']);ov[0]+=len(ho);ov[2]=nz[2]
    extra=[a-b for a,b in zip(nz,ov)];assert min(extra)>=0
    res=dict(physical_FP_grouped_totals=new,grouped_one_two_three=b,central_HH=split[1,0,0],odd_metric=len(tab[10]),
        measured_free_physical=len(tab[4]),measured_free_FP=len(tab[5]),additional_zeros_over_two_slot_weights=[a-b for a,b in zip(old,new)],
        null_subsets_inclusion_exclusion=null,all_null_word_counts=nz,intersection_with_final_explicit_sews=ov,extra_null_words=extra,HCC_null_masks=ho,
        explicit_grouped_word_checks_SHA256=sha256(raw).hexdigest(),
        definition='Propagate exact Python integer bitsets of 66, 165 or 352 Cartesian components through each measured polynomial Hessian and the actual free numerator. At unknown vertices retain all weight-allowed coordinates. The independent three-path graph product and all physical and ghost Burnside quotients first reproduce the archived weight-only result exactly. Every new physical path count is bounded separately by its parent species/mask count. All measured low-grade words are checked forward and backward, and the single-null-transfer inclusion/exclusion is repeated on the same coordinate path program.')
    print(record('coordinate-path-inventory',res,verify),new,b,extra,flush=True);timing('coordinate-path-inventory',dict(support_seconds=mid-t,all_physical_paths_seconds=qtime-mid,wall_seconds=perf_counter()-t),verify)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)

