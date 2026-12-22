"""Direct determinant of the final uncombined ordered-permutation evaluation minor."""
from B9_ten_finish import *
def main():
    d=baseinfo();keys=d['minor_order'];tags=list(dict(keys));rows=d['row_map']
    tagmap={}
    for t in tags:
        q=t.removeprefix('B9-basis10-7600-').split('-L');s=int(q[0]);l=0 if len(q)==1 else int(q[1])
        tagmap[t]=fullframe(d,s,l)[0]
    A=np.column_stack([tagmap[t][:,j] for t,j in keys]);assert A.shape==(3653,3653)
    v=detmod(A);assert v==d['det_mod1009']!=0
    out=W/'B9-ten-raw-direct-minor.json';out.write_text(json.dumps(dict(size=3653,det_mod1009=v,tag_count=len(tagmap),
        graph_input=sha256((W/'B9-ten-final-basis.json').read_bytes()).hexdigest(),data_sha256=sha256(A.astype('<u2').tobytes()).hexdigest(),
        characteristic_zero_ceiling=3653,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/'B9-global-jet-bounds.json')}),separators=(',',':'))+'\n')
    print(v,sha256(out.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()

