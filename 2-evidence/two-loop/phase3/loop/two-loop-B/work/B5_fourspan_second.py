"""Four-span Spin2 derivative in angular five, insensitive to unrestricted angular 0 and 2."""
from B5_fourspan_casimir import R,P,put,scale,matrices,apply
from B5_fourspan_positive import elementary
def harmonic(z,n,a):
    v=scale(z)
    for h in range(int(n%4!=0),min(n,24-n)//2+1,2):
        if h==a:continue
        q={m:-(n*n*pow(4,-1,P)+h*(h+4))*x%P for m,x in v.items()}
        for i in range(4):
            for j in range(4):
                for m,x in elementary(elementary(v,i,j),j,i).items():put(q,m,x)
        inv=pow(a*(a+4)-h*(h+4),-1,P)
        v={m:x*inv%P for m,x in q.items() if x%P}
    return v
def main():
    _,I,_,_,_,_,_=R.family()
    i2=R.wedge(I,I);i3=R.wedge(I,i2)
    cases=[(8,4,i2),(12,6,i3)]
    cols=[]
    for n,a,z in cases:
        # Components of I^2 below four and of I^3 below six have harmonic degree <=2.
        sign,cells=matrices()[0]
        w=apply(scale(z),sign,cells)
        v=harmonic({m:x for m,x in w.items() if m.bit_count()==10},10,5)
        cols.append(v)
        print('second',n,len(v), min(v) if v else None,flush=True)
    if cols[0]:
        m=min(cols[0])
        print('second read',m,cols[0][m],cols[1].get(m),flush=True)
        assert all((108*cols[0].get(m,0)-cols[1].get(m,0))%P==0 for m in set(cols[0])|set(cols[1]))
if __name__=='__main__':main()
