"""Export individual modular tensor coefficients for rational reconstruction."""
from B5_soft_top_pair_rank import *
def run():
    path=Path(f'B5-two-hard-fast-{P}.npy')
    if P==1000003:path=Path('B5-two-hard-fast-million.npy')
    if path.exists():R=np.load(path)
    else:R=globals()['rankrun'](2);np.save(path,R)
    R,cs,_=rr(R,P);assert R.shape[1]-1 not in cs
    co=np.zeros(R.shape[1]-1,np.int64);co[cs]=R[:,-1]
    begin=0;out={}
    for n,key in enumerate(families()):
        t=Tensors(key);cc=co[begin:begin+t.n];begin+=t.n
        if not np.any(cc):continue
        for j,el in enumerate(t.data):
            if el is not None:out[f'arr_{n}_{j}']=(el[1]@cc%P).astype(np.int32)
    np.savez_compressed(f'B5-soft-pair-coeff-{P}.npz',**out)
    print('export',P,len(out))
from B5_soft_top_pair_rank import run as rankrun
if __name__=='__main__':run()
