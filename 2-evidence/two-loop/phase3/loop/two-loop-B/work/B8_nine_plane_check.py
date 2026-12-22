"""Independent Gram-determinant and genuine Spin-lift checks on the 501 fixed-plane rows."""
from B8_nine_plane_d9 import W,PACK,PUB,ZipFile,Path,Q,fmpz_mat,sha256,json
import gzip
from math import lcm
from itertools import combinations
def ip(a,b):return sum(x*y for x,y in zip(a[:5],b[5:]))+sum(x*y for x,y in zip(a[5:],b[:5]))
def gamma(x):
    den=lcm(*(Q(v).denominator for v in x))
    z=[[0]*32 for i in range(32)]
    for col in range(32):
        for j in range(5):
            b=1<<j;sg=(-1)**((col&(b-1)).bit_count())
            val=2*x[j] if col&b else x[5+j]
            z[col^b][col]+=int(val*den)*sg
    return fmpz_mat(z),den
def mat(p):return fmpz_mat([list(row) for row in p])
def main():
    path=W/'B8-nine-plane-d9.json';a=json.loads(path.read_bytes());assert a['nondegenerate']==len(a['rows'])==501
    with ZipFile(PACK) as z:
        g=json.loads(z.read('d9-ordinary-cut-coverage.json'))['geometries'][0]
        fixed=json.loads(gzip.decompress(z.read('d9-fixed-inputs.json.gz')))
    h=[[x+y for x,y in zip(c,d)] for c,d in zip(g['center'],g['hard_velocity'])]
    m=[0]*10;m[4]=m[9]=1;e=[0]*10;e[0]=1
    charts=[];allspin=0;D9={}
    for j,row in enumerate(a['rows']):
        c,d=row['ray'];v=[[c*x+d*y for x,y in zip(xa,xb)] for xa,xb in zip(g['at_one_dual_a'],g['at_one_dual_b'])]
        M=mat(h[:9])*mat(v[:9]).transpose();G=M+M.transpose();det=int(G.det())
        assert det
        N=row['normal'];D=Q(row['norm']);assert ip(N,N)==D and D*Q(row['radius'])==2
        ratio=Q(det,D);assert ratio<0
        from math import isqrt
        assert isqrt(abs(ratio.numerator))**2==abs(ratio.numerator) and isqrt(ratio.denominator)**2==ratio.denominator
        if j not in (0,44,164,260,500):continue
        radius=Q(row['radius']);s=row['reflection_sign_at_radius'];n=[s*x for x in N[:5]]+[s*radius*x for x in N[5:]]
        w=[x-y for x,y in zip(n,m)];d2=Q(row['reflection_length']);b=e[:];b[5]=d2/2
        W1,wd=gamma(w);B,bd=gamma(b);lift=B*W1;rev=W1*B
        product=Q(d2*wd*bd);assert product.denominator==1
        spin_den=int(product);U=mat([[int(i==j) for j in range(32)] for i in range(32)])
        assert lift*rev==spin_den**2*U
        P=[list(x)+[radius*t for t in y] for x,y in zip(h,v)]
        for p in P:
            q=[a-2*ip(p,w)*t/d2 for a,t in zip(p,w)]
            q=[a-2*ip(q,b)*t/d2 for a,t in zip(q,b)]
            assert ip(q,m)==ip(q,q)==0
            X,xd=gamma(p);Y,yd=gamma(q)
            assert yd*(lift*X*rev)==(xd*spin_den**2)*Y
            allspin+=1
        charts.append([j,str(det),str(ratio)])
    cov=list(map(int,fixed['raw_integer_covector']));upper=fixed['relative_columns_numerator']
    assert len(cov)==262 and sum(map(bool,cov))==231 and len(upper[0])==419
    assert all(sum(a*x for a,x in zip(cov,col))==0 for col in zip(*upper))
    eta=dict((k,int(n)) for k,n in fixed['primitive_row_weights'])
    assert all(sum(eta.get(k,0)*Q(q) for k,q in zip(fixed['primitive_labels'],col))==0 for col in zip(*fixed['primitive_upper_columns']))
    val=sum(Q(int(k),int(fixed['mixed_denominator']))*a for k,a in zip(fixed['mixed_numerators'],cov))
    assert val==int(fixed['expected_source_value']) and val%1009==950 and val%65537==62671
    dest=W/'B8-nine-plane-check.json';dest.write_text(json.dumps(dict(
        Gram_determinants_nonzero=501,spin_conjugations=allspin,spin_sample=charts,upper_annihilations=[419,11],
        integer=str(val),residues=[950,62671],signed_integer_sha256=sha256(str(val).encode()).hexdigest(),
        inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),path,PACK)}),separators=(',',':'))+'\n')
    print(501,allspin,'430 exact upper kills',val%1009,val%65537,sha256(dest.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
