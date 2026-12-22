"""Complete the minor with concentrated positive graphs, recovering actual uncombined coordinates."""
from B9_ten_full_increment import *
from B9_ten_rare import rare,tailtag
def complete(tags):
    path=W/'B9-ten-complete-basis.json';d=json.loads(path.read_bytes());rr=d['rows']
    order=d.get('minor_order',[(t,j) for t,cs in d['features'].items() for j in cs]);initial=d['r'];t=monotonic()
    if initial==3653:
        d['row_map']=[['base',j] for j in rr]
    else:
        alltags=set(tags)|{k for k,j in order}
        old={k:readraw(k) for k in alltags};tail={k:readraw(tailtag(k)) for k in alltags}
        A=np.column_stack([old[k][rr,j] for k,j in order]);C0=np.column_stack([tail[k][:,j] for k,j in order])
        rng=np.random.default_rng(771093);z1=[];z2=[]
        for k in tags:
            p=rng.integers(0,P,size=(2600,32),dtype=np.uint16);z1.append(multiply(old[k][rr],p));z2.append(multiply(tail[k],p))
        Z=np.hstack(z1);Zr=np.hstack(z2);Y=solve(A,Z);R=(Zr.astype(np.int32)-multiply(C0,Y).astype(np.int32))%P
        er=pickrows(R);rank=len(er)
        print('extra concentrated graphs',rank,'total',initial+rank,round(monotonic()-t,1),flush=True)
        assert initial+rank<=3653
        if not rank:return
        left=solve(A.T,C0[er].T).T
        res=np.hstack([(tail[k][er].astype(np.int32)-multiply(left,old[k][rr]).astype(np.int32))%P for k in tags])
        pc=sorted(pickrows(res.T));assert len(pc)==rank
        minor=detmod(res[:,pc]);assert minor;order=list(order)+[(tags[i//2600],i%2600) for i in pc]
        d['row_map']=[['base',j] for j in rr]+[['rare',j] for j in er]
        d['graphs']+= [rare(1100)[i] for i in er];d['minor_order']=order;d['r']=initial+rank
        d['rare_extension']=dict(prev=d['det_mod1009'],minor=minor,graphs=er,rows=pc,tags=tags,
            inputs={tailtag(k):sha256((root/(tailtag(k)+'-out.bin')).read_bytes()).hexdigest() for k in alltags})
        d['det_mod1009']=d['det_mod1009']*minor%P
    d['inputs'][Path(__file__).name]=sha256(Path(__file__).read_bytes()).hexdigest()
    dst=W/'B9-ten-final-basis.json';dst.write_text(json.dumps(d,separators=(',',':'))+'\n')
    print('complete basis',d['r'],d['det_mod1009'],sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':complete(['B9-basis10-7600-'+v for v in sys.argv[1:]])

