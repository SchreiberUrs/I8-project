"""Test separation of the classical source on jets whose pure neutral background admits the rigid ghost."""
from time import monotonic
from pathlib import Path
from hashlib import sha256
import sys,json
from clebsch_jet_probe import calc,randjets,np,hc
from clebsch_upper_projection import Projection,pivots,cov

def main():
    for file,pin in hc.PINS.items():assert sha256(file.read_bytes()).hexdigest()==pin
    n=int(sys.argv[1]) if len(sys.argv)>1 else 264;p=int(sys.argv[2]) if len(sys.argv)>2 else 1009
    left=[];pos=[];st=monotonic()
    for first in range(0,n,16):
        a,z=calc(randjets(min(16,n-first),first),p);left.append(a);pos.extend(map(int,z))
        if first%64==0:print("jet rows",min(first+16,n),flush=True)
    a=np.vstack(left);y=np.array(pos,dtype=np.int64);proj=Projection(p);b,u=proj.project(a)
    pool=np.column_stack((b,u));out=np.column_stack((pool,y))
    print("ranks of A, AK, relative, unrestricted, with source",[cov.rank(m,p) for m in (a,a@proj.K,b,pool,out)],flush=True)
    ci=pivots(out,p)[0];ri=pivots(out[:,ci].T,p)[0]
    print("source independent",430 in ci,"rows needed",len(ri),"seconds",round(monotonic()-st,2),flush=True)
    if "--save" in sys.argv:
        np.savez_compressed(hc.HERE/f"clebsch-jet-{n}-{p}.npz",binary=a,relative=b,upper=u,source=y,pivot_cols=ci,pivot_rows=ri)
if __name__=="__main__":main()

