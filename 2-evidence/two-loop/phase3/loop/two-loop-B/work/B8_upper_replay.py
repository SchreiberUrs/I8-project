"""Rebuild the alternative upper row read by directly summing released 5- and 7-wave frame amplitudes."""
from B8_nine_plane_d9 import W,PACK,PUB,ZipFile,json,sha256,Q
from pathlib import Path
from math import gcd,lcm
import gzip,sys
sys.set_int_max_str_digits(0)

def main():
    rowfile=W/'B8-upper-cost.json';d=json.loads(rowfile.read_bytes())
    SEP=PACK.parents[2]/'order3-centered-separation/order3-centered-separation.zip'
    with ZipFile(SEP) as z:
        tests=json.loads(gzip.decompress(z.read('morning-affine-tests.json.gz')))['rows']
    with ZipFile(PACK) as z:
        f=json.loads(gzip.decompress(z.read('d9-fixed-inputs.json.gz')))
        mix=json.loads(gzip.decompress(z.read('d9-seven-evaluation-map.json.gz')))
        assert mix['labels']==f['labels']
        weights=list(map(int,d['weights']));row=list(map(int,d['raw_covector']));div=int(d['raw_divisor'])
        assert gcd(*row)==1 and [r['row'] for r in tests]==d['primitive_labels']==f['primitive_labels']
        assert all(sum(v*r['coeff'][i] for v,r in zip(weights,tests))==div*row[i] for i in range(262))
        for col in zip(*f['relative_columns_numerator']):assert sum(x*y for x,y in zip(row,col))==0
        for col in zip(*f['primitive_upper_columns']):assert sum(x*Q(y) for x,y in zip(weights,col))==0
        nf=len(mix['frames']);incoming=[0]*nf
        for k,rr in zip(row,mix['rows']):
            for i,c in rr:
                v=Q(c)*8;assert v.denominator==1
                incoming[i]+=k*v.numerator
        den={b:int(z.read(f'd9-physical-coefficients-{b}.txt').splitlines()[0]) for b in (5,7)}
        sz=lcm(*den.values());seen=set();total=0;keep={5:0,7:0}
        for b in (5,7):
            for line in z.read(f'd9-daughter-values-{b}.txt').splitlines():
                i,val,*_=map(int,line.split());assert i not in seen and len(mix['frames'][i][1])==b
                seen.add(i);k=incoming[i]
                if k:keep[b]+=1
                total+=k*val*(sz//den[b])
        assert len(seen)==nf
        c=Q(total,8*sz)
        assert sum(keep.values())==d['new_weighted_frames']==148468 and c==Q(d['value'])
        digest=sha256(str(c).encode()).hexdigest()
        assert digest==d['source_value_sha256']
        result=W/'B8-upper-replay.json';result.write_text(json.dumps(dict(frame_counts=keep,source=str(c),
            source_sha256=digest,total_upper_columns=430,
            inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (rowfile,PACK,SEP,Path(__file__))}),separators=(',',':'))+'\n')
        print(keep,digest,sha256(result.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()
