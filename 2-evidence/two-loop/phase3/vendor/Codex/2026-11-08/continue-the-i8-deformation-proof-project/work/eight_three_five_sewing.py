"""Seven-span physical 3|5 residue, using a fixed screen helicity and the complete 5D sextic."""
from itertools import combinations
from math import prod
import json,numpy as np
import eight_four_four_sewing as E
A=E.A;P=A.P;Q=A.Q;T=A.T;N=A.S.N

def adapted(L):
    a,b=L[:,:2].T;O=P.O0[:4,:4]
    Y=L[:,:2].T@O;cols=P.rref(Y)[1];dual=np.zeros((4,2),dtype=object);dual[cols]=P.reverse(Y[:,cols])
    u,v=dual.T;v=v+(u@O@v)*a;H=np.column_stack((a,u,b,v))
    assert np.array_equal(H.T@O@H,O)
    return N.inv(H)@L
def groupvec(L,i):
    M=A.D.pp(L,i);assert M[0,1]+M[2,3]==0
    return np.array([M[0,2],M[1,3],M[0,3],-M[1,2],M[0,1],0,0],dtype=object)
def sq(x):return x[0]*x[1]+x[2]*x[3]+x[4]**2-x[5]**2-x[6]**2
def left(seed):
    l,t=T.m.frame(4,seed)
    def unit(v):
        z=np.array(v,dtype=object);mat=np.column_stack((z[-1],A.companion(z[-1])))
        return (P.reverse(mat)@z.T).T
    l,t=unit(l),unit(t);p,q,e,f,h,u,v=np.eye(7,dtype=object)
    X=[]
    for a,b in zip(l,t):
        X.append(a[0]*b[0]*(-p)+a[1]*b[1]*(-p-q+v)+a[0]*b[1]*(e+u+f)-a[1]*b[0]*f)
    assert np.array_equal(X[-1],-p) and all(not sq(z) for z in X)
    # One negative external graviton, hence the negative internal state of the quartet.
    k=T.m.br(l[0],l[-1])**8*T.m.f4(l,t,1)
    assert k==(T.m.br(l[0],l[-1])*T.m.br(t[1],t[2]))**4
    pi=prod(T.m.s(l,t,i,j) for i,j in combinations(range(3),2))
    return np.array(X),k,pi
def selected(G,b):
    for ext in combinations(range(2,12),3+b):
        cols=(1,)+ext;ws={}
        for q in combinations(range(4),b):
            ws[sum(1<<x for x in q)]=N.det(G[[0,1,2,3,*[4+x for x in q]]][:,cols])
        if any(ws.values()):yield cols,ws
def component(old,b,ws):
    return Q(4)**(b-2)*sum(Q(v)*prod(ws[(int(mask)>>(4*i))&15] for i in range(4)) for mask,v in old.items() if (int(mask)&15).bit_count()==b)
def run():
    G=A.M.S.frame(428);L=adapted(G[:4])
    right=np.array([groupvec(L,j) for j in range(6)]);assert right[0,0]==1 and not np.any(right[0,1:])
    for seed in (731,132,137,142,829):
        try:x,k,pi=left(seed)
        except ValueError:continue
        legs=np.vstack((x[:3],right[1:]));assert not np.any(legs.sum(0)) and all(not sq(z) for z in legs)
        gr=np.array([[-sq(a+b)+sq(a)+sq(b) for a in legs[:7]] for b in legs[:7]],dtype=object)
        cuts=[c for n in (2,3,4) for c in combinations(range(8),n) if n<4 or c[0]==0]
        zero=[c for c in cuts if not sq(legs[list(c)].sum(0))]
        if len(P.rref(gr)[1])==7 and zero==[(0,1,2)]:break
    else:raise ArithmeticError('no isolated 3|5 cut')
    actual=json.loads((P.root/'seven-actual-order3-pair-428.json').read_text())['sextic']
    f=json.loads((P.root/'six-five-plane-all-states-428.json').read_text())
    core=[]
    for cols,ws in selected(G,1):
        x3=component(actual,1,ws);x2=component(f['seed'],1,ws)
        if not x3 or not x2:continue
        Z=np.vstack((G[:4],np.array([ws[1<<i] for i in range(4)],dtype=object)@G[4:]))
        vals=[]
        for n in (73,573):
            try:
                xx=A.M.S.P.reconstruct(Z,n,order=1)[0]
                yy=A.M.S.P.reconstruct(Z,n)[0]
            except ValueError:break
            assert yy/4==x2;vals.append(xx/4)
        if len(vals)!=2:continue
        assert vals[0]==vals[1]
        parts=[-k*x3/pi,-k*x2,-k*pi*vals[0]]
        core=dict(columns=cols,source_reads=list(map(str,(x3,x2,vals[0]))),placements=list(map(str,parts)),mixed=str(sum(parts)))
        if all(parts):break
    assert core and all(parts)
    for cols,ws in selected(G,2):
        pure=-k*component(f['exchange'],2,ws)
        if pure:break
    assert pure
    rec=dict(seed=seed,gram_rank=7,only_cut=zero[0],quartic=str(k),pi=str(pi),legs=legs.tolist(),mixed=core,
             exchange=dict(columns=cols,lambda_cubed=str(pure)),right_sextic=428)
    (P.root/'eight-three-five-sewing.json').write_text(json.dumps(rec,default=str))
    print('three mixed placements',core['placements'],'R4 cubed',pure,flush=True)
if __name__=='__main__':run()
