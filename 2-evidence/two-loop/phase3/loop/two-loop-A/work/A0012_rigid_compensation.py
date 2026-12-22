"""Off-shell lower gauge rows removing every antifield-free ten-field top contact.
These identities are equalities of raw wave tensors, before any test polynomial.
The master-action terms involving antifields are a separate block.
"""
from A0012_physical_kernels import *
from A0012_cut_bridge import combine,interior,lspin,rspin,sym,sympair,sdot
from collections import Counter
from hashlib import sha256
import gzip
def compensated(p,state):
    pv=sparse(p);v=next(j for j,c in enumerate(p) if c)
    n={G['dual'](v):Q(1,p[v])};assert sdot(pv,n)==1 and not sdot(n,n)
    parity,delta=G['charge'](pv,{0:1},state)
    if parity:
        z=rspin(n,delta)
        assert lspin(pv,z)==delta
        return {'susy':z} if z else {}
    H,F=delta
    H={(i,j):w for (i,j),w in H.items() if i<=j}
    t=sympair(n,H);xi=combine((1,t),(-sdot(n,t)/2,pv))
    assert H==combine((2,sym(pv,xi)))
    C=interior(n,F);assert F==G['formwed_vec'](pv,C)
    return {k:z for k,z in [('diffeomorphism',xi),('two_form',C)] if z}
def external():
    fs,weights=vp.load_public();hs,vel,cuts=hdata()
    hard=basis(neg_matrix(hs,(0,2)),(0,2),15)['positive']
    pool={};reads=[]
    def place(i,a,odd_wave):
        key=(i,tuple(a),odd_wave)
        if key in pool:return key
        h=hs[i]
        if odd_wave:
            s=odd(h,add(a,scale(-Q(dot(a,h),h[4]),unit(5,4))))
        else:
            s=form(h,a)
            for j,k in hard:
                if i==j:s=G['charge'](sparse(h),{1<<k if k<5 else mask(PAIRS[k-5]):1},s)
        if s[0]:s=(1,rs_gauge(h,slot_n(h,h,h),s[1]))
        p=tuple(h)+(0,)*6
        pool[key]=(s,compensated(p,s));return key
    for row,w in enumerate(weights):
        if not w:continue
        neutral=tuple(place(i,tuple(fs[row][2][i])+(0,),False) for i in range(8))
        for ori in range(2):
            for axis in range(4):
                charged=tuple(place(i,unit(5,axis),i==8+ori) for i in (8,9))
                reads.append((neutral+charged,Q(w)*(-1 if ori else 1)/8))
    return hs,pool,reads
def main():
    hs,pool,reads=external();counts=Counter();terms=Counter()
    for word,weight in reads:
        for j,k in enumerate(word):
            for tag in pool[k][1]:
                counts[tag]+=1;terms[tag,k,word[:j]+word[j+1:]]+=weight
    keys=list(pool);index={k:i for i,k in enumerate(keys)}
    dump=lambda z:[[str(k),str(v)] for k,v in z.items()]
    data=dict(states=[dict(slot=i,potential=a,charged_odd=o,lower={tag:dump(z) for tag,z in val[1].items()}) for (i,a,o),val in pool.items()],
              reads=[[[index[k] for k in w],str(v)] for w,v in reads],sign='inherited Koszul polarization sign when moving the odd generator through earlier fields; orientational sign uses the original signed charged trace')
    raw=json.dumps(data,separators=(',',':')).encode()
    (TRACK/'work/A0012-rigid-compensation.json.gz').write_bytes(gzip.compress(raw,mtime=0))
    print(json.dumps(dict(unique_wave_labels=len(pool),unique_nonzero_by_gauge={tag:sum(tag in z for s,z in pool.values()) for tag in counts},
        pure_spin_top_products=len(reads),expanded_lower_gauge_rows=dict(counts),
        nonzero_reads_after_identical_label_grouping=dict(Counter(k[0] for k,v in terms.items() if v)),
        sha256=sha256(raw).hexdigest(),
        exact_universal_identity='R_epsilon,1(phi_i)=R_0(lambda_i) on every participating tensor; kills the unconstrained, antifield-free B_10 derivative column before imposing covariance, Ward, translation or positivity conditions.'),indent=2))
if __name__=='__main__':main()

