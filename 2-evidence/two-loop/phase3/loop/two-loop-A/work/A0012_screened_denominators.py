"""Exact structural denominator orbits after vertex boost feasibility on the
actual screened upper. Orbit stabilizers include duplicated neutral momenta.
A route is accepted once if at least one virtual species/weight assignment exists.
"""
from A0012_top_boost_routes import endpoint,mapping,apply,add
from A0012_ordinary_species import comps
from itertools import product
from functools import cache
from collections import Counter
from math import factorial
from pathlib import Path
from time import perf_counter
import json,sys
O=(0,0,0);N=(1,0,0);C=(0,1,0);U=(0,0,1)
def solve(tag,E,remove=False):
    sl=2*(E-12)
    def space(f):return ('HCS','vw','vw') if f else ('HCS',)*3
    @cache
    def end(f,d,right):
        out=[]
        for k in product(*space(f)):
            m=endpoint(k,d,tag,sl,right)
            if m:out.append((k,m))
        return tuple(out)
    @cache
    def next_(f,ax,d,states):
        out=Counter()
        for k,z in states:
            for b in space(f)[ax]:
                op=mapping(k[ax],b,ax,d,tag,sl)
                if op:
                    m=apply(z,op)
                    if m:out[k[:ax]+(b,)+k[ax+1:]]|=m
        return tuple(sorted(out.items()))
    @cache
    def arrive(f,L,paths,filter_axis=-1,want_C=False):
        m=end(f,L,False)
        if filter_axis>=0:m=tuple((k,z) for k,z in m if (k[filter_axis]=='C')==want_C)
        for ax,path in enumerate(paths):
            for d in path:m=next_(f,ax,d,m)
        return dict(m)
    def ok(f,L,R,paths):
        if remove and L==R==O and sum(bool(v) for v in paths)==1:
            ax=next(i for i in range(3) if paths[i]);right=end(f,R,True)
            no=arrive(f,L,paths,ax,False);yes=arrive(f,L,paths,ax,True)
            return any((no.get(k,0)|(yes.get(k,0) if k[ax]!='C' else 0))&v for k,v in right)
        st=arrive(f,L,paths)
        return any(st.get(k,0)&v for k,v in end(f,R,True))
    def signs(L,R,paths):
        vals=[ok(False,L,R,paths)]
        for a in range(3):vals.append(ok(True,L,R,(paths[a],paths[(a+1)%3],paths[(a+2)%3])))
        return (vals[0],vals[1],any(vals[1:]),any(vals))
    gen=Counter();fix=Counter();dup=Counter();numforms=0
    for a in range(10):
        for b in range(10):
            if a==b:continue
            seq=tuple(C if j==a else U if j==b else N for j in range(10))
            temp=[]
            if E==13:temp=[(O,O,seq,False)]
            else:
                temp=[(seq[0],O,seq[1:],False),(O,seq[-1],seq[:-1],False)]
                # Sort the two coloured slots of a double block once.
                for j in range(9):
                    x,y=seq[j:j+2]
                    if x<=y:temp.append((O,O,seq[:j]+(add(x,y),)+seq[j+2:],x==y==N))
            for L,R,ins,twin in temp:
                for i,j,k in comps(len(ins)):
                    paths=ins[:i],ins[i:i+j],ins[i+j:]
                    ss=signs(L,R,paths);numforms+=1
                    for d,v in enumerate(ss):
                        if v:
                            gen[d]+=factorial(8)//(2 if twin else 1)
                            if twin:fix[d]+=factorial(6)
            if E==12:
                pA=((),(),seq[:-1]);pB=((),(),seq[1:])
                x=signs(O,seq[-1],pA);y=signs(seq[0],O,pB)
                for d,both in enumerate(map(all,zip(x,y))):
                    if both:dup[d]+=factorial(8)
    g=[gen[i]-dup[i] for i in range(4)];f=[fix[i] for i in range(4)]
    assert all((a+2*b)%4==0 for a,b in zip(g,f))
    return dict(generic=g,one_fixed_pair=f,actual=[(a+2*b)//4 for a,b in zip(g,f)],duplicate_labels=[dup[i] for i in range(4)],symbolic_routes=numforms,transfer_cache=next_.cache_info().currsize)
def main():
    tag=sys.argv[1];e=int(sys.argv[2]);t=perf_counter();out=solve(tag,e,len(sys.argv)>3)
    ref=json.loads((Path(__file__).parent/'A0012-onepoint-denominators.json').read_bytes())['data'][{'C':'0,10,0','H':'1,9,0'}[tag]][str(e)]
    assert all(a<=b for a,b in zip(out['generic'],ref['generic']))
    print(json.dumps(dict(tag=tag,E=e,seconds=perf_counter()-t,counts=out,columns=['physical','FP directed fixed role','FP any role','union']),indent=2))
if __name__=='__main__':main()
