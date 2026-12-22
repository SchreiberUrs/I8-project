"""Extend the double-Poisson obstruction relation to all neutral spectra with a missing momentum direction."""
from rank_three_unisolvent import sites,allprofiles,blocks
from double_poisson_slice import exact
from clebsch_jet_probe import np,hc,inds,cuts,pairs,dual,sgn
from collections import Counter
from hashlib import sha256
from time import monotonic
import json,sys
def inputs(batch):
    f={};g={};n=len(batch)
    for d in range(1,8):
        for I in inds(d):
            f[I]=np.zeros(n,np.int64);g[I]=np.zeros(n,np.int64)
    f[2,][:]=1;g[3,][:]=1;f[0,1][:]=1;f[2,2][:]=1
    for j,row in enumerate(batch):
        for (t,a,b,c),v in row:(f,g)[t][(0,)*a+(1,)*b+(2,)*c][j]=v
    return f,g
def raw(f,g):
    n=len(f[0,]);out=[]
    for d in range(7):
        z=np.zeros((n,len(inds(d)),6),np.int64)
        for k,I in enumerate(inds(d)):
            for X,Y,m in cuts(I):
                xx=[tuple(sorted(X+(j,))) for j in range(4)];yy=[tuple(sorted(Y+(j,))) for j in range(4)]
                for j,(a,b) in enumerate(pairs):z[:,k,dual[j]]+=int(sgn[j])*m*(f[xx[a]]*g[yy[b]]-f[xx[b]]*g[yy[a]])
        out.append(z.astype(object))
    return out
def run(save):
    path=hc.HERE/'double-poisson-obstruction.json';z=json.loads(path.read_bytes());B=np.array(list(map(int,z['raw_binary_coefficients'])),dtype=object);y=int(z['source80_factor'])
    nodes=sites();st=monotonic();hist=Counter();h=sha256()
    for i in range(0,len(nodes),16):
        batch=nodes[i:i+16];a,k=exact(raw(*inputs(batch)));hist[k]+=len(a)
        assert np.array_equal(a[:,:-1]@B,a[:,-1]*y),i
        for row in a:h.update((','.join(map(str,row))+'\n').encode('ascii'))
        if (i+16)%512==0:print('rank-three sites',i+16,'seconds',round(monotonic()-st,1),flush=True)
    r=dict(missing_coordinate=3,canonical_gradient_F=[0,0,1],canonical_hessian_F=[[0,1,0],[1,0,0],[0,0,1]],
           possible_degree_profiles=len(allprofiles()),unisolvent_sites=len(nodes),support_blocks=len(blocks()),methods=dict(hist),
           full_raw_integer_row_stream=h.hexdigest(),shared_relation_sha256=sha256(path.read_bytes()).hexdigest(),seconds=round(monotonic()-st,1))
    if save:(hc.HERE/'rank-three-unisolvent-certificate.json').write_text(json.dumps(r,indent=2)+'\n',encoding='utf-8')
    print(r,flush=True)
if __name__=='__main__':run('--save' in sys.argv)

