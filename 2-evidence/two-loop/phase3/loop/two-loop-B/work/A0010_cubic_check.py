"""Compare the physical 5D pair sewing to the archived 4D MHV dressing
at exact on-shell cuts, including a mixed-helicity configuration."""
from A0010_sew import *
from A0010_angular import four
def check(seed,cut,neg,conjugate=False):
    l,t=M.m.frame(6,seed)
    # Label 5 = fused leg. The common-left-column cut splits it without recoil.
    l=l[:5]+[l[5],l[5]];ts=[F(3),F(-2)]
    t=t[:5]+[ts,[t[5][0]-ts[0],t[5][1]-ts[1]]]
    if conjugate:l,t=t,l
    blocks=[four(a,b) for a,b in zip(l,t)];shell(blocks)
    I=np.eye(14,dtype=int).astype(object)
    X=np.array([I[2*k+int((k in neg)^conjugate)] for k in range(7)],dtype=object)
    gs,L,keep,gamma=align(blocks,*cut)
    h,Y=fused(X,*cut,gs,keep)
    got=[-gamma**2*h**4*v for v in central(L,Y)]
    if conjugate:l,t=t,l
    chi=(7,-2);i,j=cut;u=[M.m.br(chi,v) for v in l]
    rr=M.m.add(M.m.scale(t[i],u[i]),M.m.scale(t[j],u[j]))
    tt=[rr]+[t[k] for k in keep];base=M.bases(tt)
    fits=json.loads((Path(__file__).parent/'A0010-graviton-lower.json').read_bytes())['fits']
    exp=[-M.m.br(t[i],t[j])**2*M.m.br(l[neg[0]],l[neg[1]])**8*sum(F(c)*v for c,v in zip(f,base))/(u[i]**2*u[j]**2) for f in fits]
    assert got==exp,(h,gamma,got,exp)
    return dict(frame=seed,opposite=conjugate,negative=neg,helicity_control=str(got[2]))
def main():
    controls()
    return [check(137,(5,6),n,flip) for n in [(0,1),(1,5)] for flip in (False,True)]
if __name__=='__main__':print(json.dumps(main(),indent=2))
