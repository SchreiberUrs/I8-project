"""Burnside census of unmarked two-loop theta graphs with distinct external labels."""
from itertools import product
from math import factorial
from time import perf_counter
import json
from A0012_ordinary_species import CAP,R,O,I,vertex,inverse,orient,unpack,truncate,contract
from A0013_angular_transfer import controls
from A0019_primitive_price import load,key
def V(f):return vertex(orient(f,'P'),'P')
def W(f):return vertex(''.join(f),'F')
def const(p):return int(p.to_dict().get((0,0,0,0),0))
def combine(*ps):
    z=I
    for p in ps:z=truncate(z*p)
    return z
def projections():
    ps='HCS';gs='vw';K={a:V(a+a) for a in ps};full=inverse(ps,'P')
    J=[[I if i==j else O for j in range(3)] for i in range(3)]
    occupied=[[full[i][j]-J[i][j] for j in range(3)] for i in range(3)]
    # Each item in these three lists has 0,1,2 or 3 occupied inverse paths.
    # Under a permutation of labelled paths, a cycle of length >1 must be empty.
    trans=[O]*4;cycle=[O]*4;rev=[O]*4;both=[O]*4;crev=[O]*4;fg=[O]*4
    for a,b,c in product(ps,repeat=3):
        for i,X in enumerate((J,occupied)):
            trans[i]+=combine(V(a+a+b),X[ps.index(b)][ps.index(c)],V(a+a+c))
        if not const(V(a+b+c)):continue
        for mask in range(8):
            rev[mask.bit_count()]+=combine(*(K[s] if mask>>i&1 else I for i,s in enumerate((a,b,c))))
    for a in ps:
        cycle[0]+=combine(V(a*3),V(a*3));crev[0]+=const(V(a*3))
        for b in ps:
            if const(V(a+a+b)):both[0]+=I;both[1]+=K[b]
        for b in gs:
            if const(W(b+b+a)):fg[0]+=I;fg[1]+=K[a]
    return full,dict(t=trans,c=cycle,d=rev,dt=both,dc=crev,fd=fg)
def split_baseline(P):
    ps='HCS';gs='vw';G=inverse(gs,'F');A=list(product(range(3),repeat=3));B=list(product(range(3),range(2),range(2)))
    C={k:V(''.join(ps[i] for i in k)) for k in A}
    H={(i,a,b):W(gs[a]+gs[b]+ps[i]) for i,a,b in B}
    res=[[O]*4 for _ in range(2)]
    for pbase,typ,tops,dim in (([P,P,P],0,C,(3,3,3)),([P,list(zip(*G)),G],1,H,(3,2,2))):
        # Interpolate the number of occupied paths from four values of a single marker.
        vals=[]
        nodes=(0,1,-1,2)
        for zz in nodes:
            controls();paths=[]
            for pp in pbase:
                paths.append([[(I if i==j else O)+zz*(v-(I if i==j else O)) for j,v in enumerate(row)] for i,row in enumerate(pp)])
            Z=contract(tops,paths,dim)
            vals.append(truncate(sum((Z[k]*tops[(k[0],k[2],k[1])] if typ else Z[k]*tops[k] for k in tops),O)))
        p0,v1,vm1,v2=vals;even=(v1+vm1-2*p0)//2
        odd=(v1-vm1)//2;cubic=(v2-p0-4*even-2*odd)//6
        res[typ]=[p0,odd-cubic,even,cubic]
    return res
def main():
    st=perf_counter();controls()
    raw=load('A0012-ordinary-species')['census'];old=load('A0019-primitive-price-scalar')['per_local_vertex_price']
    P,fix=projections();p,f=split_baseline(P)
    maps={t:[unpack(poly) for poly in v] for t,v in dict(**fix,p=p,f=f).items()}
    bare=unpack(P[1][1]);pal=unpack(V('CC'));data={};rates=load('A0012-price')['rates_by_even_bin'];group=load('A0012-grouped-price')['grouped_rate']
    for k in old:
        hist=tuple(map(int,k.split(',')));n=sum(hist);tag=str(max(4,n+n%2));v=raw.get(k,[])
        rows=[];cost=0;tot=[0,0,0];inventory={i:[0,0,0] for i in range(4)}
        for e,p0,f0 in v:
            kk=(*hist,e);j0=bare.get(kk,0) if e>3 else 0;j1=pal.get(kk,0)
            assert (j0+j1)%2==0;short=(j0+j1)//2
            per=[]
            for o in range(4):
                z={t:m[o].get(kk,0) for t,m in maps.items()}
                aa=z['p']+3*z['t']+2*z['c']+z['d']+3*z['dt']+2*z['dc']
                bb=z['f']+z['fd'];assert aa%12==0 and bb%2==0,(k,e,o,z)
                channels=[aa//12,bb//2,0]
                if o==1:
                    channels=[channels[0]-3*short,channels[1]-short,short]
                assert min(channels)>=0
                inventory[o]=[i+j for i,j in zip(inventory[o],channels)]
                per.append(channels)
            assert sum(m.get(kk,0) for m in maps['p'])==p0 and sum(m.get(kk,0) for m in maps['f'])==f0
            row=list(map(sum,zip(*per)));tot=[i+j for i,j in zip(tot,row)]
            rows.append([e,j0,j1,per])
        for x,y in zip(tot,[*rates[tag],group[tag]]):cost+=x*y
        data[k]=dict(by_E=rows,by_occupied=inventory,orbits=tot,seconds=cost,previous=old[k])
    print(json.dumps(dict(action='S3 permutes the physical theta paths; C2 interchanges the two cubic vertices. Directed FP has a remaining involution after fixing its physical edge and ghost orientation. External labels remain fixed. Ordered species inherit Koszul signs.',
        units=data,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
