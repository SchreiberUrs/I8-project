"""All species-resolved neutral C/H path images on the target flux module.
Each independent loop numerator and flux is enlarged separately.
"""
from time import perf_counter
from collections import Counter
from A0013_neutral_towers import fluxes,bosonic,pauli,image,controls,np
from scipy.sparse import eye
import json
def main():
    controls();t=perf_counter();g=fluxes();sizes,ops=bosonic(g,'all',return_ops=True)
    levels={s:eye(n,format='csr',dtype=np.int64) for s,n in sizes.items()}
    traces={};positive=set(levels);zeros=set()
    for depth in range(1,9):
        controls();after={}
        for word,V in levels.items():
            for s in sizes:
                pair=s+word[-1]
                if pair not in ops:continue
                a=word+s
                B=image(ops[pair],V,sizes[s]);traces[a]=B.record()
                if B.cols:
                    after[a]=B.mat(sizes[s]);positive.add(a)
                else:zeros.add(a)
        levels=after
        if not levels:break
    assert not levels
    # Minimal forbidden substrings suffice on arbitrarily long paths.
    minimal=sorted((w for w in zeros if all(w[i:j] not in zeros for i in range(len(w)) for j in range(i+1,len(w)+1) if (i,j)!=(0,len(w)))),key=lambda x:(len(x),x))
    assert all(any(v in w for v in minimal) for w in zeros)
    rp=[d['rank'] for d in pauli(g)];assert rp[-1]==0
    print(json.dumps(dict(flux_dimension=len(g),RS_image_ranks=rp,first_forbidden_boson_words=minimal,
        live_by_insertion_count=dict(Counter(len(w)-1 for w in positive)),images=traces,seconds=perf_counter()-t,
        convention='Each letter is an internal species. Two successive letters mark one neutral insertion. Every zero is an exact zero for arbitrary routed momenta and independent target-neutral strengths. Shorter forbidden substrings are retained once.'),indent=2))
if __name__=='__main__':main()
