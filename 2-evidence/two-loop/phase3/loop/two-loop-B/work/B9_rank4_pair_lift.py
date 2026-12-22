"""Full first-normal singlet nonet lift and null-height diagnostic for the ambient decet class."""
from B9_rank4_normal import *
def run():
    result={}
    for kind in ('cvv','vvvvv'):
        data={}
        for name,am in [('plane',False),('ambient',True)]:
            mm=matrices(kind,am);A=diff(mm,1,0);Z=ker(A);data[name]=dict(input=A.ncols(),rank=A.rank(),cycles=Z.ncols())
            if kind=='cvv' and am:
                st=states(mm,1,0);p=st.index(((0,),(1,1,1),0));assert Z.ncols()==1 and Z[p,0]
                q=Z/Z[p,0];data['ambient']['normalized']=[[s,str(q[j,0])] for j,s in enumerate(st) if q[j,0]]
                sm=matrices(kind,False);ss=states(sm,1,0);ids=[st.index(w) for w in ss];proj=Mat([q.tolist()[i] for i in ids])
                assert proj.rank()==1 and not any((diff(sm,1,0)*proj).entries());data['plane_components']=[[w,str(proj[j,0])] for j,w in enumerate(ss) if proj[j,0]]
            if kind=='vvvvv':
                st=states(mm,1,0);hh,ee,ff=[sl2(x,st,0) for x in (H,E,F)]
                cas=hh*hh+2*(ee*ff+ff*ee);assert cas*Z==24*Z
        result[kind]=data
    assert [result['cvv'][v]['cycles'] for v in ('plane','ambient')]==[3,1]
    m=matrices('cvvv',True);st=states(m,1,1);D=diff(m,1,1);B=diff(m,0,0);Z=ker(D)
    p=st.index(((0,),(1,1,1,1),0));read=Mat(1,D.ncols());read[0,p]=1
    assert not any((read*B).entries()) and (read*Z).rank()==1 and Z.ncols()-B.rank()==1
    # With a repeated v label the z_i^2 condition contracts both independent spin rows,
    # forcing its z_i term to zero, then z_i z_j forces the remaining components to zero.
    doc=dict(nonet=result,decet=dict(null_read=st[p],incoming=B.rank(),closed=Z.ncols(),reads_all=1),inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in
        (Path(__file__),W/'B9_rank4_normal.py',W/'B9-rank4-normal.json')})
    f=W/'B9-rank4-pair-lift.json';f.write_text(json.dumps(doc,separators=(',',':'))+'\n')
    print(result,sha256(f.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run()

