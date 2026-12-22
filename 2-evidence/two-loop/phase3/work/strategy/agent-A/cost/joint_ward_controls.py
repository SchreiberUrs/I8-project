"""Check the coherent-orbit nuisance rows from literal exterior variation after Spin(7) rotation."""
from ast import literal_eval
from collections import Counter
from math import comb
from time import process_time
import json
from joint_signed_ward import Ranks,physical_blocks,leg_masks,np,read,COST,check_stop,nmod_mat
from ward_physical_fock import generators

def control(p,seed):
    t=process_time();r=Ranks(p,seed);rng=np.random.default_rng(seed)
    words=[]
    for i in range(8):
        word=[]
        for _ in range(5):
            for k in rng.permutation(6):word.append((int(k),int(rng.integers(1,p))))
        words.append(word)
    def rotate(v,d,leg):
        gg=generators(d);gg=gg+[x.T for x in gg]
        for k,a in words[leg]:
            z=v.copy();fac=1;term=v
            for l in range(1,10):
                term=gg[k]@term%p
                if not np.any(term):break
                fac=fac*a*pow(l,-1,p)%p
                z=(z+fac*term)%p
            else:raise ValueError('exterior root nilpotence bound')
            v=z
        return v
    tab=read(COST/'coherent-ward-profiles.json')['verified_local_masks']
    ranks=Counter();tests=0
    for code,mask in tab.items():
        f,q,ir,d,bad=literal_eval(code)
        if not bad:continue
        deg=4-q;e=deg-d
        old,_=physical_blocks(deg,p);out,inv=physical_blocks(e,p)
        v=next(b[:,0] for a,g,b in old if a==ir and g==f)
        leg=(tests*5+3)%8;vec=rotate(v,deg,leg);ms=leg_masks(deg);target=leg_masks(e);ix={m:i for i,m in enumerate(target)}
        V=np.zeros((len(target),8),np.int64)
        for i,m in enumerate(ms):
            for j in range(8):
                if bool(m>>j&1)!=(d==1):continue
                V[ix[m^(1<<j)],j]+=(-1)**((m&((1<<j)-1)).bit_count())*vec[i]
        names=[g for a,g,b in out for _ in range(b.shape[1])]
        literal=inv[[i for i,g in enumerate(names) if g in bad]]@V%p
        predicted=r.frames[leg][(d+1)//2][[j for j in range(8) if mask>>j&1]]
        rk=mask.bit_count()
        assert nmod_mat(literal.tolist(),p).rank()==rk
        assert nmod_mat(np.vstack((literal,predicted)).tolist(),p).rank()==rk
        ranks[rk]+=1;tests+=1
    # Single-flavour external charges both have projective coefficients (1,t_i).
    # Signed site with isotropic two-row spinor frame and central slope zero.
    signs=[(-1)**i*comb(8,i) for i in range(9)]
    assert all(sum(c*i**k for i,c in enumerate(signs))==0 for k in range(3))
    return dict(p=p,seed=seed,rotated_local_maps=tests,rank_distribution=ranks,cpu_s=process_time()-t)

def main():
    rows=[]
    for p,seed in ((65521,1397),(65519,14491)):
        check_stop();rows.append(control(p,seed))
    check_stop();(COST/'joint-ward-exterior-controls.json').write_text(json.dumps(rows,indent=2)+'\n',encoding='ascii')
    print(rows)
if __name__=='__main__':main()
