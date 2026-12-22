"""Right inverse on the three B reads for specifying a simultaneous compatible-tail normalization."""
from B6_3111_result import W,P,mat,minor,json,np
def modular():
    z=json.loads((W/'B6-3111-result-flag0.json').read_bytes())
    H=mat(z['combined_lower']);rank=H.rank()
    if rank!=3:return dict(rank=rank)
    cols=z['minor']['columns'];S=mat([[int(H[i,j]) for j in cols] for i in range(3)])
    B=S.inv();assert S*B==mat(np.eye(3,dtype=int).tolist())
    gx=json.loads((W/'B6-3321-GX-result-flag0.json').read_bytes())['normalized']+[z['labelled'][z['chosen']][0]]
    v=mat([[u] for u in gx]);sol=B*v
    return dict(rank=rank,pivot_h=cols,pivot=[[int(S[i,j]) for j in range(3)] for i in range(3)],right_inverse=[[int(B[i,j]) for j in range(3)] for i in range(3)],GX_in_pivot_coordinates=[int(sol[i,0]) for i in range(3)],GX=gx)
def exact():
    from flint import fmpq_mat
    dirs=[]
    for group in ('3321','3111'):
        path=W/f'B6-{group}-rational-reads-0.json'
        if not path.exists():return None
        rr=json.loads(path.read_bytes());rows=rr['homogeneous']
        if group=='3111':
            index=json.loads((W/'B6-3111-result-flag0.json').read_bytes())['chosen'];rows=[rows[index]]
        dirs+=rows
    z=modular();cols=z['pivot_h'];s=fmpq_mat([[q[j] for j in cols] for q in dirs]);b=s.inv();assert s*b==fmpq_mat(np.eye(3,dtype=int).tolist())
    return dict(pivot_h=cols,determinant=str(s.det()),right_inverse=[[str(b[i,j]) for j in range(3)] for i in range(3)])
if __name__=='__main__':
    z=dict(modular=modular(),exact=exact());(W/'B6-lower-tail-normalization.json').write_text(json.dumps(z,indent=1)+'\n');print(z)
