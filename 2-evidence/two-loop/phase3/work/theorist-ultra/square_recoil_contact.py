"""Full eleven-dimensional momenta, transports and a ten-strength test of the square-recoil formula."""
import rank_three_angular_contact as ct0
from rank_three_angular_fields import *
from clebsch_pencil_dual import test
from hashlib import sha256
def geometry(row,j,tau):
    t=tau*tau;pair,m=RULE['support'][row];idx=next(i for i,c in enumerate(CENS) if c['color_pair']==pair);c=CENS[idx]
    r=load('square-recoil-ordinary.json')['curves'][idx];d=list(map(Q,r['velocity']))
    h=[pad(tuple(map(Q,p))) for p,l in zip(c['centered_frequencies'],PAT) for _ in range(l)]
    mn=[b for count,cap in zip(m,PAT) for b in [0]*(cap-count)+[1]*count]
    kb,ky,B,Y,N1,N2=at(t,j);forms=[hc.form(k[:5],(a if b else u)[:5]) for k,b in zip(h,mn)];cs0=[*forms,charge(B),charge(Y)];V=[]
    for i,(base,ds,vel) in enumerate(zip(h+[kb,ky],r['beta13'],d)):
        l1,l3=map(Q,ds);be=(0,l1,0,l3);bb=(0,)*5+be+(-coorddot(be,TARGET)/Q(2),0)
        p=add(base,add(scale(tau*vel,n),scale(t,bb)));assert dot(p,p)==dot(p,N1)==dot(p,N2)==0;V.append(p)
        if i<8:assert not ivec(p,cs0[i])
        else:
            screen=scale(1/Q(base[4]),E[9]);cs0[i]=[project(screen,p,f) for f in cs0[i]]
            assert all(not ivec(p,f) for f in cs0[i])
    assert not any(map(sum,zip(*V)))
    return V,cs0,N1,N2
def read(row,j,tau,args,prime):
    K,C,N1,N2=geometry(row,j,tau);ct0.U=N1;ct0.W=N2
    x=ct0.Sample.__new__(ct0.Sample);x.K=K;x.p=prime;x.M={};x.ff=[wedge(k,c) for k,c in zip(K[:8],C[:8])];x.hard=[[wedge(k,f) for f in c] for k,c in zip(K[8:],C[8:])]
    return x.read(*args,'main')
def run(save):
    ref=load('rank-three-balanced-strength.json');j=ref['axis'];row=ref['row'];arg=ref['graph_argument'];tt=[0,1,2,3,-1];v=[read(row,j,Q(t),arg,0) for t in tt];A=Q(ref['exact_return']);assert v[0]==A and v[-1]==v[1]
    slope=2*v[1]-A;assert all((1+t**4)*q==A+slope*t*t for t,q in zip(tt,v));w=test([],[1,4],1);assert sum(a*b for a,b in zip(w,v[1:3]))==A
    rec=dict(curves_sha256=sha256((hc.HERE/'square-recoil-ordinary.json').read_bytes()).hexdigest(),control_sha256=sha256((hc.HERE/'rank-three-balanced-strength.json').read_bytes()).hexdigest(),row=row,axis=j,root_parameter=list(map(str,tt)),ordinary_and_target_values=list(map(str,v)),projector_numerator=list(map(str,(A,slope))),two_square_weights=list(map(str,w)),recovered=str(A))
    if save:(hc.HERE/'square-recoil-contact.json').write_text(json.dumps(rec,indent=2)+'\n',encoding='ascii')
    print('square pencil full ten-strength values',list(map(str,v)),'target',A,'slope',slope)
if __name__=='__main__':run('--save' in sys.argv)

