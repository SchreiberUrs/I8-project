"""Transport the released normalized centered detector to exactly supersymmetric pure-neutral Clebsch jets."""
import json,sys,os
from math import lcm
from fractions import Fraction as Q
from pathlib import Path
from time import monotonic
from hashlib import sha256
from clebsch_jet_probe import calc,randjets,np,hc
from clebsch_upper_projection import gz,pivots
N=288
OUT="clebsch-exact-detector.json";DATA="clebsch-integral-jets.npz"
def input_columns():
    d=hc.archive(hc.FIX,"gram-affine-matrix-cert.json")
    K=np.zeros((787,364),dtype=object)
    for i,(col,(den,terms)) in enumerate(zip(d["rem"],d["rhs"])):
        K[col,i]=int(den)
        for k,c in terms:K[d["cols"][k],i]=-int(c)
    U=hc.archive(hc.DUAL,"d2-section-columns.json")["local_scalar_lifts"]
    S=gz("local-data")["particular"]
    cols=[];ds=[]
    for col in list(zip(*U))+[S]:
        q=list(map(Q,col));den=lcm(*(v.denominator for v in q));ds.append(den);cols.append([int(v*den) for v in q])
    J=np.column_stack((K,np.array(cols,dtype=object).T))
    return J,ds
def jet_data(save):
    rows=[];ys=[]
    for start in range(0,N,16):
        a,z=calc(randjets(min(16,N-start),start),0);rows.append(a);ys.extend(map(int,z))
    a=np.vstack(rows);ys=np.array(ys,np.int64)
    if save:np.savez_compressed(hc.HERE/DATA,binary=a,source80=ys)
    return a,ys
def flint_types():
    try:from flint import fmpz_mat,fmpq_mat
    except ImportError:
        where=os.environ.get("I8_FLINT_PATH",str(Path.home()/"Documents"/"Codex"/"I8-allorder"/"morning-libs"))
        sys.path.insert(0,where);from flint import fmpz_mat,fmpq_mat
    return fmpz_mat,fmpq_mat
def run():
    for file,pin in hc.PINS.items():assert sha256(file.read_bytes()).hexdigest()==pin
    st=monotonic();save="--save" in sys.argv
    if "--replay-jets" in sys.argv or not (hc.HERE/DATA).is_file():a,pos=jet_data(save)
    else:
        read=np.load(hc.HERE/DATA);a,pos=read["binary"],read["source80"]
    loc=gz("local-data");source=hc.archive(hc.DUAL,"d2-source-only-dual.json")
    G=np.array(loc["binary"],np.int64);w=np.array(list(map(int,source["raw_integer_covector"])),dtype=object)
    J,den=input_columns()
    # Exact integer BLAS is unnecessary for the portable verification, which tests a single weighted row.
    expected=w@G.astype(object); read_old=Q(source["value"])
    assert Q(expected@J[:,-1],den[-1])==read_old
    assert np.array_equal(80*(a.astype(object)@J[:,-1]),den[-1]*pos.astype(object))
    if "--verify" in sys.argv:
        data=json.loads((hc.HERE/OUT).read_text());idx=data["support"];num=list(map(int,data["numerators"]));de=int(data["denominator"])
    else:
        p=1009;M=(a%p)@np.array(J%p,np.int64)%p
        ci=pivots(M,p)[0];idx=pivots(M[:,ci].T,p)[0];print("solving on",len(ci),"jets and columns",flush=True)
        Z,R=flint_types();big=Z(a[idx].tolist())*Z(J[:,ci].tolist())
        rhs=Z([list(expected@J[:,ci])]).transpose()
        q=R(big.transpose()).solve(R(rhs),algorithm="dixon");ni,de=q.numer_denom();de=int(de)
        num=[int(ni[i,0]) for i in range(len(idx))]
    assert len(idx)==len(num);computed=np.array(num,dtype=object)@a[idx].astype(object)
    diff=computed-de*expected;assert not np.any(diff@J)
    assert Q(sum(n*int(pos[i]) for i,n in zip(idx,num)),80*de)==read_old
    if save:
        data=dict(jets=N,support=idx,numerators=list(map(str,num)),denominator=str(de),raw_classical_value=str(read_old),
                  normalization="Divide these rational weights once more by raw_classical_value to obtain source value one.",
                  columns_verified=J.shape[1],jet_sha256=sha256((hc.HERE/DATA).read_bytes()).hexdigest(),
                  field="V=df wedge dg; v_i=h_i wedge a_i with h_i=k+p, a_i=p for a scalar Fourier pair.",
                  ensemble="randjets from clebsch_jet_probe.py, seed 75539+59*index; gradients and all symmetric derivatives through order seven.")
        (hc.HERE/OUT).write_text(json.dumps(data,indent=2)+"\n",encoding="ascii")
    print("exact identities",J.shape[1],"nonzero weights",sum(bool(x) for x in num),"denominator digits",len(str(de)),
          "source equals the released row",True,"seconds",round(monotonic()-st,2),flush=True)
if __name__=="__main__":run()

