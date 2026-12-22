"""Independent 11-dimensional pointwise checks of the second boundary witness."""
import gzip,json
from itertools import permutations
from fractions import Fraction as Q
from random import Random
from time import perf_counter
from A0019_eleven_volume import FULL,vec,blade,wedge,interior,prodvec,iv
from A0019_nine_forms import ROOT,chart,vp,form,weight,EPS,SIGN
from A0012_boson_response import inner,lower
from A0013_angular_transfer import controls
def ip(a,b):return inner(a,lower(b))
def eval11(waves): 
    # Fixed order X,A,B,C,D,Y,E,F,G. Each entry is (momentum,strength).
    P=[p for p,f in waves];F=[f for p,f in waves]
    U=prodvec((F[0],F[1],iv(F[2],P[0])))
    if not U:return 0
    U*=ip(iv(F[3],P[0],P[8]),iv(F[4],P[0],P[7]))
    if not U:return 0
    V=ip(iv(F[5],P[4]),iv(F[6],P[0]))
    V*=ip(iv(F[7],P[5],P[1]),iv(F[8],P[5],P[4]))
    return U*V
def main():
    st=perf_counter();H,A,allp=chart();func,_=vp.load_public();rng=Random(389)
    data=json.loads((ROOT/'A0012-onepoint-contact.json').read_bytes())['charged']
    tests=0;wrong=0;nz=[];ratios=set()
    with gzip.open(ROOT/'A0012-upper-payload-1.jsonl.gz','rt') as stream:
        for line in stream:
            controls()
            f,o,a,_,bos,_=json.loads(line);s=9-o;b=8+o
            cs={int(k):Q(v) for k,v in data[4*o+a]['physical']['C']}
            fy=wedge(blade(vec(allp[s])),cs)
            fy0={k:v for k,v in fy.items() if weight(k)==0}
            C=[form(H[i],tuple(func[f][2][i])+(0,))[1][1] for i in range(8)]
            N=[wedge(blade(vec(allp[i])),c) for i,c in enumerate(C)]
            forms=[]
            for c in C:
                z={}
                for l in range(4):
                    for j in range(4):
                        if l==j:continue
                        mm=(1<<(5+l))|(1<<(5+j))|(1<<9)
                        z[l,j]=(1 if l<j else -1)*c.get(mm,0)
                forms.append(z)
            def elem(i,j,k):
                return sum(H[j][l]*v*H[k][t] for (l,t),v in forms[i].items())
            packets=[]
            for m,(t,v,kv) in bos:
                if t!='C' or m.bit_count()!=1:continue
                i=m.bit_length()-1;pm=[u+w for u,w in zip(allp[b],allp[i])]
                z=wedge(blade(vec(pm)),{k:Q(v)*w for k,w in kv})
                packets.append((i,vec(pm),z))
            local=0
            for it in range(350):
                m,pm,fx=rng.choice(packets)
                I=rng.sample([i for i in range(8) if i!=m],7)
                J,K,L,M,E,F,G=I
                base=[(pm,fx)]+[(vec(allp[i]),N[i]) for i in I[:4]]+[(vec(allp[s]),fy)]+[(vec(allp[i]),N[i]) for i in I[4:]]
                v=eval11(base);tests+=1
                X={k:q for k,q in fx.items() if weight(k)==3}
                d=wedge(X,wedge(blade(vec(H[J])),blade(vec(H[K])))).get(31|(1<<10),0)
                ff=sum(SIGN[l,t,c,z]*forms[J][l,t]*forms[K][c,z] for l,t,c,z in EPS)
                g=ip(iv(fy0,vec(H[M])),iv(N[E],vec([u+w for u,w in zip(H[b],H[m])])))
                val=d*ff*g*H[b][4]**3*H[s][4]**2*elem(L,G,M)*elem(M,F,L)*elem(F,J,G)*elem(G,M,F)
                assert bool(v)==bool(val),(v,val)
                if val:
                    ratios.add(Q(v,val));nz.append([o,a,m,I,str(v),str(val)]);local+=1
                a1,b1=rng.choice([(0,j) for j in (1,2,3,4,5,6,7,8)]+[(5,j) for j in (1,2,3,4,6,7,8)])
                other=base.copy();other[a1],other[b1]=other[b1],other[a1]
                assert not eval11(other)
                wrong+=1
                if local==3:break
    assert len(ratios)==1 and len(nz)>=4
    print(json.dumps(dict(tested=tests,forbidden_assignments=wrong,
          nonzero=nz,full_to_reduced_ratio=str(ratios.pop()),seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
