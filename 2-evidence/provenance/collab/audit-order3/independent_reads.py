"""Usage: python -B independent_reads.py PATH_TO_EXTRACTED_D9. All scalar arithmetic is exact."""
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations
from math import gcd, prod
from pathlib import Path
import gzip
import json
import random
import struct
import sys

packet = Path(sys.argv[1])
def load_json(name):
    with gzip.open(packet / name, 'rt') as stream:
        return json.load(stream)

def parity(seq):
    return (-1) ** sum(x > y for x, y in combinations(seq, 2))

@cache
def minor(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1)**j * v * minor(tuple(r[:j] + r[j+1:] for r in rows[1:]))
               for j, v in enumerate(rows[0]) if v)

def dot(a, b):
    return sum(x*y for x, y in zip(a,b))

def add(vectors):
    return tuple(map(sum, zip(*vectors)))

def read_frames():
    buf = memoryview((packet/'d9-ordinary-cubic-frames.bin').read_bytes())
    count, = struct.unpack_from('<i',buf)
    step = 8*32+28*12
    assert len(buf)==4+step*count
    for i in range(count):
        raw=list(struct.iter_unpack('<8i',buf[4+i*step:4+i*step+256]))
        yield tuple(r[:4] for r in raw),tuple(r[4:] for r in raw)

def binary_sample(frames, expected):
    import numpy as np
    words=[list(map(int,s.split())) for s in (packet/'d9-local-graphs.txt').read_text().splitlines()]
    positions=random.Random(17112026).sample(range(262*787),1000)
    nonzero=0
    pos_by_row={}
    for point in positions:
        r,c=divmod(point,787)
        pos_by_row.setdefault(r,[]).append(c)
    perm=np.array(list(permutations(range(6))))
    for row,columns in pos_by_row.items():
        h,a=frames[row]
        for g in columns:
            w=np.array(words[g]).reshape(6,2)
            value=0
            for i,j in combinations(range(8),2):
                coefficient=minor((h[i],a[i],h[j],a[j]))
                if coefficient==0: continue
                rest=[v for v in range(8) if v not in (i,j)]
                pol=np.array(rest)[perm]
                hs=h+(add((h[i],h[j])),)
                # The distinguished seventh argument is the momentum of the vector.
                # Object entries keep all products and permutation sums in Python integers.
                table=np.array([[[minor((h[k],a[k],x,y)) for y in hs] for x in hs] for k in range(8)],dtype=object)
                terms=[]
                for root in (8,i,j):
                    lab=np.column_stack((pol,np.full(720,root)))
                    m=table[pol,lab[:,w[:,0]],lab[:,w[:,1]]]
                    terms.append(int(m.prod(axis=1).sum()))
                value+=coefficient*(terms[0]-terms[1]-terms[2])
            assert value==expected[row][g],(row,g,value,expected[row][g])
            nonzero+=bool(value)
    print('Binary sample: seed 17112026, 1000 distinct entries,',nonzero,'nonzero;',len(pos_by_row),'rows',flush=True)

units=tuple(tuple(int(i==j) for j in range(5)) for i in range(5))
@cache
def det_dual(rows):
    return tuple((-1)**(4+j)*minor(tuple(r[:j]+r[j+1:] for r in rows)) for j in range(5))

def opened(h,t,odd):
    n=det_dual(h)
    if not any(n):return (0,)*5
    normal=[dot(v,n) for v in t]
    result=[0]*5
    if odd is None:
        for i,j in combinations(range(4),2):
            scale=prod(normal[k] for k in range(4) if k not in (i,j))
            if scale:
                coefficient=det_dual((h[i],t[i],h[j],t[j]))
                for a in range(5): result[a]+=scale*coefficient[a]
    else:
        x=t[odd]
        for i in range(4):
            if i==odd:continue
            factor=prod(normal[k] for k in range(4) if k not in (i,odd))
            hu,au=dot(h[i],x),dot(t[i],x)
            for a in range(5): result[a]+=factor*(h[i][a]*au-t[i][a]*hu)
    return tuple(result)

def primitive(x):
    m=gcd(*x)
    return tuple(a//m for a in x),m

def mixed(frames,expected):
    # Use only the frame labels and cold-rebuilt seven-leg values, never the stored
    # sparse sewing rows or their functional pullback.
    obj=load_json('d9-seven-evaluation-map.json.gz')
    raw=obj.pop('frames')
    del obj
    def key(v):return tuple((tuple(h),tuple(x)) for h,x in v)
    frame_ids={(key(v),key(f)):j for j,(v,f) in enumerate(raw)}
    del raw
    values={}
    for b in (5,7):
        with (packet/f'd9-physical-coefficients-{b}.txt').open() as stream:
            denominator=int(stream.readline())
        with (packet/'D9-native-replay'/f'd9-daughter-values-{b}.txt').open() as stream:
            for line in stream:
                j,v,*_=line.split()
                values[int(j)]=Fraction(int(v),denominator)
    total_cuts=0
    rows=[]
    for row,(hh,aa) in enumerate(frames):
        h=tuple(v+(0,) for v in hh)+(units[4],)
        h=h+(tuple(-v for v in add(h)),)
        value=0
        for reverse in (0,1):
            odd=8+reverse
            for e in units[:4]:
                t=tuple(v+(0,) for v in aa)+(e,e[:4]+(reverse*dot(e,h[9]),))
                assert dot(t[odd],h[odd])==0
                for I in combinations(range(10),4):
                    total_cuts+=1
                    inside=odd in I
                    oh=tuple(h[i] for i in I)
                    wave=opened(oh,tuple(t[i] for i in I),I.index(odd) if inside else None)
                    if not any(wave):continue
                    pol,scale=primitive(wave)
                    vectors=[]; forms=[]
                    (forms if inside else vectors).append((add(oh),pol))
                    for j in range(10):
                        if j in I:continue
                        q,g=primitive(t[j])
                        scale*=g
                        (vectors if j==odd else forms).append((h[j],q))
                    if len(set(vectors))!=len(vectors):continue
                    # The kinetic orientation is + for an odd external quintic leg.
                    # Seven- and five-form upper blocks have opposite suspension signs.
                    sign=(-1)**(reverse+(not inside)+(len(forms)-1)//2)*parity(vectors)
                    frame=(tuple(sorted(vectors)),tuple(sorted(forms)))
                    if frame not in frame_ids:
                        raise KeyError((row,reverse,e,I,frame))
                    value+=sign*scale*values[frame_ids[frame]]
        rows.append(value/8 if isinstance(value,Fraction) else Fraction(value,8))
        assert rows[-1]==expected[row],(row,rows[-1],expected[row])
    print('Mixed: all',len(rows),'rational rows agree;',total_cuts,'labelled cut/spin contractions;',sum(map(bool,rows)),'nonzero rows',flush=True)
    return rows

if __name__=='__main__':
    q=load_json('d9-fixed-inputs.json.gz')
    frames=list(read_frames())
    if 'upper' in sys.argv[2:]:binary_sample(frames,q['binary_matrix'])
    if 'lower' in sys.argv[2:]:
        expected=[Fraction(v,q['mixed_denominator']) for v in q['mixed_numerators']]
        rows=mixed(frames,expected)
        val=sum(int(a)*v for a,v in zip(q['raw_integer_covector'],rows))
        assert val==Fraction(q['expected_source_value'])
        print('Source mod 1009:',val.numerator*pow(val.denominator,-1,1009)%1009)

