"""Disconnected four-plane tests at paired 4D frames with a common 3D Fock projection."""
from B4_six_soft import *

def halfturn(v,G):
    cre=[(m,q) for m,q in G if m[0][1]]
    ann=[(m,q) for m,q in G if not m[0][1]]
    assert len(cre)==len(ann)==8
    for moves,c in cre:
        (b,_),(a,_)=moves
        am,q=next((t,w) for t,w in ann if t[0][0]==a and t[1][0]==b)
        assert c*q%P==1
        z={}
        for m,w in v.items():
            if bool(m>>a&1)!=bool(m>>b&1):z[m]=w
            else:
                act=am if m>>a&1 else moves
                phase=q if m>>a&1 else c
                (l,s),=apply_op(m,[(act,I*phase)]).items()
                z[l]=s*w%P
        v=z
    return v

def base(f):
    H=M.H
    L=H.frame(np.array(f['A']),f['v'],P)
    _,l,b=H.kinematics(L,P);m=int(b[0,0]);s=H.sgn
    E=np.column_stack(((l[0]+l[-1])%P, (l[0]-l[-1])*pow(2*m,-1,P)%P))
    D=s[:,None]*E[:,::-1]%P
    A=next(pair for pair in H.edges if (int(L[0,pair[0]])*int(L[1,pair[1]])-int(L[0,pair[1]])*int(L[1,pair[0]]))%P)
    red,_,_=M.rr(np.column_stack((L[:,A],np.eye(2,dtype=np.int64))),P)
    B=np.zeros((6,2),dtype=np.int64);B[list(A)]=red[:,2:]
    B=(B-D@(E.T@B%P))%P
    B=(B-(s[:,None]*L.T)@(B.T@(s[:,None]*B)%P)*pow(2,-1,P))%P
    assert np.array_equal(L@B%P,np.eye(2,dtype=np.int64))
    assert not np.any(B.T@(s[:,None]*B)%P) and not np.any(E.T@B%P)
    return L,E,B,D

def flag_at(lam,til,B,D):
    H=M.H;det=F.det4
    Q=lam@B%P
    dl=det(Q)
    assert dl
    red,_,_=M.rr(np.column_stack((Q,np.eye(2,dtype=np.int64))),P)
    d=(D-B@(red[:,2:]@(lam@D%P)%P))%P
    g={z:det(lam[:,z]) for z in H.edges}
    t={z:det(til[:,z]) for z in H.edges}
    def star(q,z):
        c=tuple(sorted(set(range(6))-set(z)))
        return H.parity(z+c)*q[c]%P
    u4=[star(g,z) for z in F.minors[4]]
    forms=[]
    for i,j,k in H.tri:forms.append((t[j,k]*d[i]-t[i,k]*d[j]+t[i,j]*d[k])%P)
    W=np.column_stack((B,d))
    area=sum(star(t,z)*det(W[list(z),:]) for z in F.minors[4])*pow(dl,-1,P)%P
    return dl,area,np.array(list(t.values())),np.array(u4),np.array(forms)
def one_pol(r,data):
    dl,area,t,g,forms=data
    a,b,n=r['a'],r['b'],r['n'];k=a-b
    ws={2:t[None,:],3:(forms[:,0][None,:]+np.arange(k+1)[:,None]*forms[:,1][None,:])%P,4:g[None,:]}
    out=[]
    for tab in r['tableaux']:
        tab=tuple(map(tuple,tab))
        z=F.sym_table(tab,n)[None,:].astype(np.int64)
        for v in tab:z=z*ws[len(v)][:,F.maps[v]]%P
        vs=z.sum(axis=1)%P
        if len(vs)==1 and k:vs=np.repeat(vs,k+1)
        out.append(M.vander(k,P)@vs%P)
    return np.array(out).T*(pow(dl,8,P)*pow(area,b,P)%P)%P
def parity_rows(recs,waves,blocks,n,frames):
    X,G=spinops()
    vs=[halfturn(v,G) for v in waves]
    assert all(halfturn(v,G)==w for v,w in zip(vs,waves))
    A=matrix([linear_image(v,X) for v in waves+vs])
    A=A[M.rr(A,P)[2]];a,b=np.hsplit(A,2)
    outs=[]
    for h,f in enumerate(frames):
        L,E,B,D=base(f);s=M.H.sgn
        z=np.array([[1,2+h],[3+h,5]],dtype=np.int64)@E.T%P
        L1=(L+z)%P;T=L*s%P
        assert not np.any(L1@T.T%P)
        fr=flag_at(L1,T,B,D);rf=flag_at(T*s,L1*s,B,D)
        p={(r['a'],r['b']):(one_pol(r,fr),one_pol(r,rf)) for r in recs}
        ma=np.zeros((len(A),n),dtype=np.int64)
        for r,row,col in blocks:
            one,two=p[r['a'],r['b']];k,m=one.shape
            ma[:,col:col+m]=(a[:,row:row+k]@two-b[:,row:row+k]@one)%P
        outs.append(ma)
    return np.vstack(outs)
def main():
    recs,waves,blocks,n,small,G=setup()
    frames=json.loads((ROOT/'four-flag-trace-certificate.json').read_bytes())['fixtures']
    mats=[parity_rows(recs,waves,blocks,n,frames)]
    _,cols,_=M.rr(mats[0],P);print('chirality rank',len(cols),'high remain',129-len(cols),flush=True)
    R=evaluate(recs,blocks,n,[high_test(waves,small,G,d) for d in range(2)],frames)
    S=soft_eval(recs,blocks,n,soft_tests(waves,small,3))
    for ma in R+S:
        mats.append(ma);_,cols,rs=M.rr(np.vstack(mats),P)
        print('combined rank',len(cols),'high remain',129-len(cols),flush=True)
if __name__=='__main__':main()
