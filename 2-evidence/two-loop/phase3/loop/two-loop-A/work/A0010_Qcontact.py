"""Direct characteristic-zero source evaluation in the exact spacetime
Taylor quotient. Polarization variables encode the Bose tensor so that
every original input orbit can be paired with the rational tester."""
from A0010_Qtest import *
import A0010_boseplan as BP
from A0010_volumes import chunks
from A0010_flags import shortlist,W
from A0010_chart import install
from A0010_3210_transpose import controls
from fractions import Fraction as Q
from time import perf_counter
from hashlib import sha256
import json,sys
@cache
def plans():
    ker=[[Q(x) for x in r] for r in json.loads((W.parents[2]/'work/two-loop/chi9-seven/SEXTIC-HOMOGENEOUS-KERNEL.json').read_bytes())['kernel']]
    tab=V.J.tables();starts=np.cumsum([0]+list(map(len,tab)))
    cols=[list(V.V.inputs()[0])]+ker;orbits={}
    for b,idx,cc,z in BP.plan()[1]:
        qq=[-(r[starts[b]+idx]+r[starts[4-b]+idx])/Q(2) for r in cols]
        assert all(BP.F.red(v)==w for v,w in zip(qq,cc))
        groups=defaultdict(list)
        for (a,c),v in z.items():groups[a].append((c,v))
        orbits[b,idx]=qq,groups
    # Every omitted nonzero rational column must be an identically zero
    # Bose orbit. Check this over the integers without pruning by the prime.
    from itertools import permutations
    for b in range(3):
        for idx,(degree,word) in enumerate(tab[b]):
            if (b,idx) in orbits or not any(r[starts[b]+idx]+r[starts[4-b]+idx] for r in cols):continue
            z=Counter()
            for p in permutations(range(6)):
                xs=[];ss=[]
                for k,ids in word:
                    atom=BP.atom(k,[p[i] for i in ids]);(ss if k=='s' else xs).append(atom)
                if b!=1:raise AssertionError(('unexpected omitted even orbit',b,idx))
                u,v=xs[:2],xs[2:]
                if u[0]==u[1] or v[0]==v[1]:continue
                z[tuple(sorted(ss)),tuple(sorted((tuple(sorted(u)),tuple(sorted(v)))))]+=(-1)**(int(u[0]>u[1])+int(v[0]>v[1]))
            assert not any(z.values()),(b,idx)
    return BP.plan()[0],orbits
def arrays(K,L,B):
    ids,orbits=plans();J=V.J.K.J4;ab=list(combinations(range(4),2));six=list(combinations(range(12),6))
    a=np.array([[K.convert(v) for v in r] for r in np.vstack((L,B))],dtype=object)
    det=K.determinants(a);masses={}
    for n in ids['s']:
        i,j=divmod(n,6);masses[n]=det((0,1,2,3),(2*i,2*i+1,2*j,2*j+1))
    v=[[det((0,1,2,3,4+i,4+j),q) for i,j in ab] for q in six]
    om=[sum((int(J[r,s])*K.mul(a[r,i],a[s,j]) for r,s in zip(*np.nonzero(J))),K.zero) for i in range(12) for j in range(12)]
    @cache
    def es(t):return K.product([om[e] for e in t])
    forms={};js=list(map(int,V.js))
    for k in 'TCDE':
        ix=ids[k];tmp=[[K.zero]*6 for i in ix]
        for dest,mi,edges,sg in chunks(k,tuple(ix)):
            for n,j,d,s in zip(dest,mi,edges.T,sg):
                w=es(tuple(map(int,d)))*int(s)
                if w:
                    tmp[n]=[x+K.mul(w,y) for x,y in zip(tmp[n],v[j])]
        for n,vec in zip(ix,tmp):
            if k=='T':
                tr=sum((s*v for s,v in zip(js,vec)),K.zero)/2;vec=[v-tr*s for s,v in zip(js,vec)]
            forms[k,n]=vec
    forms['tau',0]=[K.one*s for s in js]
    return forms,masses
def evalcut(K,L,B,tests):
    forms,masses=arrays(K,L,B);ids,orbits=plans()
    M=V.C.ext[:,None]@V.J.K.JR@V.C.ext[None,:];M=M-M.transpose(1,0,2,3)
    odd={(i,j):sum((int(M[i,j,a,c])*K.y[a]*K.y[c] for a in range(4) for c in range(4)),K.zero) for i,j in combinations(range(6),2)}
    @cache
    def linear(n):return sum((x*y for x,y in zip(forms[n],K.y)),K.zero)
    @cache
    def pair(b,t):
        if not b:return K.one
        u,v=t
        if b==2:return K.mul(linear(u),linear(v))
        A,B=forms[u],forms[v]
        return sum((f*(K.mul(A[i],B[j])-K.mul(A[j],B[i])) for (i,j),f in odd.items() if f),K.zero)
    @cache
    def val(b,w):
        s,t=w
        return K.product([masses[i] for i in s]+[pair(b,t)])
    out=[fmpq(0)]*9;nonzero=[]
    for (b,idx),(cc,groups) in orbits.items():
        D=tests[b]
        if not D:continue
        z=K.zero
        for aa,terms in groups.items():
            a=val(b,aa)
            if not a:continue
            y=sum((v*val(b,n) for n,v in terms),K.zero)
            if y:z+=K.mul(a,y)
        if not z:continue
        d=sum((v*D.get(tuple(k),0) for k,v in z.terms()),fmpq(0))
        if d:
            nonzero.append([b,idx,str(d)])
            out=[x+d*cf(y) for x,y in zip(out,cc)]
    return out,nonzero
def runone(j,i,th,fi):
    controls();install()
    d=shortlist(j,th,fi);assert d
    L,B,r,pr,s=frame(j,i,4 if j==3 else 3,th,fi,d,{3:3,4:0,5:0,6:0});K=Ring(R.D)
    t=perf_counter();D=tester(K,j,i,r,s,pr);t1=perf_counter()
    a,orb=evalcut(K,L,B,D);tm=(round(t1-t,3),round(perf_counter()-t1,3))
    q=json.loads((W/f'A0010-3330-reference-{fi}.json').read_bytes())['values'][f'{j}-{th}-{i}']
    assert [BP.F.red(x) for x in a]==[q[0],*q[2:]],(j,i,th,list(map(str,a)),q)
    return dict(values=list(map(str,a)),rational_orbits=orb,seconds=tm)
if __name__=='__main__':
    print(json.dumps(runone(*map(int,sys.argv[1:]))))

