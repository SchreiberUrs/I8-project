"""Independent full-strength contraction on the adapted balanced 36 chart products of one axis."""
from rank_three_angular_contact import *
from hashlib import sha256
def run(save):
    args=([7,9,8,9,3,8,8,9],[7,4],[2,6,0,4,7,5,3,1]);r=load('rank-three-angular-rule.json');ss=list(map(Q,r['angular_s']));ww=list(map(Q,r['angular_weights']));xx=list(map(Q,r['split_weights']));p=1009;matrix=[];direct=[]
    ref=Sample(83,2,0,Q(0),1,0).read(*args,'main')
    for x in (1,2,3):
        q=Sample(83,2,x,ss[0],1,0);v=q.read(*args,'main');direct.append(v);arr=[]
        for s in ss:
            m=Sample(83,2,x,s,1,p);v1=m.read(*args,'main');v2=m.read(*args,'alt');arr.append([v1,v2])
            assert v1==red(v,p)
        matrix.append(arr)
    combined=sum(red(w,p)*red(t,p)*(d[0]-d[1]) for t,c in zip(xx,matrix) for w,d in zip(ww,c))%p
    assert combined==red(ref,p) and sum(v*x for v,x in zip(direct,xx))==ref and ref
    z=dict(rule_sha256=sha256((hc.HERE/'rank-three-angular-rule.json').read_bytes()).hexdigest(),row=83,axis=2,graph_argument=args,prime=p,ordinary_residues=matrix,three_main_constants=list(map(str,direct)),exact_return=str(ref),combined_residue=int(combined))
    print('D10F10 adapted target',ref,'three split values',list(map(str,direct)),'all 36 angular reads yield',combined,'mod',p,flush=True)
    if save:(hc.HERE/'rank-three-balanced-strength.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)

