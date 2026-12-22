"""Rank-one W20 first hook on extremal SO5 summands."""
import sys,json
from fractions import Fraction as Q
from functools import cache
from pathlib import Path
base=Path(r'<private-archive>/Codex/i8u4/project/work/continuation-until-notice-2026-11-04')
root=Path(__file__).resolve().parent
sys.path.insert(0,str(base))
import internal_rank_one_m5_hook_characters as C
import internal_rank_one_m5_model as M
import internal_rank_one_m5_polynomial as P
import internal_rank_one_m5_type74_map as E

def census(q,wt):
    return [m for m in range(1024) if m.bit_count()==q and q+(m>>4).bit_count()==wt]
@cache
def ce_adj(cm):
    return {p:z for p in census(cm.bit_count()-1,cm.bit_count()+(cm>>4).bit_count()) if (z:=M.ce_d(p).get(cm))}
@cache
def spinchar(mask):return M.weight(mask,0)
@cache
def highest(lam,sigma,q,j):
    cms=census(q,j);wt=tuple(4*x-sum(lam) for x in lam)
    cweights={cm:tuple(a-b for a,b in zip(M.weight(0,cm)[0],M.weight(0)[0])) for cm in cms}
    wa={v:[cm for cm in cms if cweights[cm]==v] for v in set(cweights.values())}
    keys=[(m,cm) for m in range(32768) if spinchar(m)[1]==sigma for cm in wa.get(tuple(a-b for a,b in zip(wt,spinchar(m)[0])),[])]
    cols=[]
    for m,cm in keys:
        z={(m,cm):1};col={}
        for a in range(3):col.update({(a,k):c for k,c in M.A(z,a,a+1).items()})
        for a,b in enumerate((False,True),3):col.update({(a,k):c for k,c in M.H(z,b).items()})
        col.update({(5,(m,c)):v for c,v in M.ce_d(cm).items()})
        col.update({(6,(m,c)):v for c,v in ce_adj(cm).items()})
        cols.append(col)
    return [{keys[j]:v for j,v in b.items()} for b in M.kernel(cols)]
def specifications(q,target):
    R,D,j={4:((3,2,1,0),15,6),7:((2,2,0,0),13,12)}[q];eff=dict(C.effective(R))
    out=[]
    for l in C.parts(D-4):
        ch=eff.get(tuple(v-l[-1] for v in l))
        if not ch:continue
        for sig,sm in C.decompose(ch).items():
            pi=tuple(x-y for x,y in zip(target,sig))
            if not pi[0]>=pi[1]>=0:continue
            pm=C.orbital(l).get(pi)
            if pm:out.append((C.B.dimension(l),l,pi,sig,pm,sm))
    return sorted(out)
def bp(q,j):
    piv={}
    for cm in census(q-1,j):
        v={k:Q(c) for k,c in M.ce_d(cm).items()}
        while v:
            k=min(v)
            if k not in piv:
                piv[k]={t:z/v[k] for t,z in v.items()};break
            c=v[k]
            for t,z in piv[k].items():M.add(v,t,-c*z)
    return piv
def run(q,t):
    j={4:6,7:12}[q];specs=specifications(q,t)
    print('rep',t,'specs',len(specs),specs[:5],flush=True)
    Y=[[0,0,1,0],[0,0,0,1],[1,0,0,0],[0,1,0,0],[1,1,1,1]]
    E.BP=bp(q+2,j+3)
    path=root/f'seven-rank-one-hook-q{q}-{t[0]}-{t[1]}.json'
    branches=json.loads((root/'seven-rank-one-characters.json').read_text())
    goal=next((r['multiplicity'] for r in branches[str(q+2)]['branches'] if tuple(r['highest'])==t),0)
    assert goal
    piv={};cols=[];keep=[]
    for _,lam,pi,sig,pm,sm in specs:
        spins=highest(lam,sig,q,j);assert len(spins)==sm,(lam,sig,len(spins),sm)
        polys=P.highest(lam,pi,pm)
        for sj,s in enumerate(spins):
            for pj,p in enumerate(polys):
                h=P.paired(p,s);v,dv=E.evalblock(h,Y);v,dv,den=E.qtop(v,dv,Y,normalize='scale')
                assert all(not E.Q(v,Y,a) for a in range(4))
                z=E.quotient(E.hook(dv));assert all(not E.quotient(E.Q(z,Y,a)) for a in range(4))
                z={k:Q(x,den) for k,x in z.items()};old=z.copy()
                while z:
                    k=min(z)
                    if k not in piv:
                        piv[k]={m:x/z[k] for m,x in z.items()};keep.append((k,(lam,pi,sig,sj,pj)));cols.append(old);break
                    c=z[k]
                    for m,x in piv[k].items():M.add(z,m,-c*x)
                print('tested',lam,pi,sig,sj,pj,'rank',len(piv),'of',goal,flush=True)
                if len(piv)==goal:
                    mat=[[str(col[k]) for col in cols] for k,r in keep]
                    rec=dict(q=q,type=t,target=goal,highest_columns=keep,selected_minor=mat,fixture=Y)
                    path.write_text(json.dumps(rec,indent=1));return
    print('partial',len(piv),goal,flush=True)
if __name__=='__main__':run(int(sys.argv[1]),tuple(map(int,sys.argv[2:])))
