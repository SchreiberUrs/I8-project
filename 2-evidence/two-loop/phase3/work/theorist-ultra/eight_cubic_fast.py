"""Compiled exterior actions and exact sparse reduction for the eight-particle cubic test."""
import eight_cubic_polarizations as original
from eight_cubic_polarizations import *
import struct,subprocess,io
def native_rows(states,forms,stride):
    S=io.BytesIO();write=lambda *v:S.write(struct.pack('<'+'i'*len(v),*v));write(stride,len(forms))
    for a in forms:
        write(len(a))
        for z in a:write(*z)
    write(len(states));S.write(np.array(states,dtype='<u4').tobytes())
    pr=subprocess.run([str(ROOT/'EightCubicWard.exe')],cwd=ROOT,input=S.getvalue(),capture_output=True,check=True)
    raw=memoryview(pr.stdout);assert struct.unpack_from('<i',raw,0)[0]==len(states);pos=4;out={}
    for m in states:
        l=struct.unpack_from('<i',raw,pos)[0];pos+=4;out[m]=raw[pos:pos+12*l];pos+=12*l
    assert pos==len(raw);return out
def fast_reduce(rows,N,P,seed=287251):
    import random
    A=[d for d in rows if d];parent=list(range(N));scale=[1]*N;dead=set()
    def root0(x):
        y=x;s=1
        while parent[y]!=y:s=s*scale[y]%P;y=parent[y]
        if parent[x]!=x:parent[x]=y;scale[x]=s
        return y,s
    while True:
        changed=False;remaining=[]
        for row in A:
            t={}
            for i,c in row.items():
                k,b=root0(i)
                if k in dead:continue
                v=(t.get(k,0)+c*b)%P
                if v:t[k]=v
                elif k in t:del t[k]
            if len(t)>2:remaining.append(t)
            elif len(t)==2:
                (i,a),(j,b)=t.items();parent[i]=j;scale[i]=-b*pow(a,-1,P)%P;changed=True
            elif len(t)==1:dead.update(t);changed=True
        A=remaining
        if not changed:break
    live=[i for i in range(N) if parent[i]==i and i not in dead];L=len(live)
    if not A or not L:return L
    if L<950:return reduce_rows(A,N,P)-(N-L)
    # Deterministically project redundant rows to a smaller matrix. Its rank gives an upper kernel bound.
    ind={q:i for i,q in enumerate(live)};r=min(len(A),L+256);Q=np.zeros((r,L),np.int64);rng=random.Random(seed)
    for d in A:
        j=rng.randrange(r);t=rng.randrange(1,P)
        for k,v in d.items():Q[j,ind[k]]+=t*v
    Q%=P
    return L-int(nmod_mat(Q.tolist(),P).rank())
def go(save,tag,l,P,stride):
    import inspect
    text=inspect.getsource(original.calc)
    start=text.index('    size=sum(');text=text[:start]+'''    allms=[m for a in g.values() for m in a]
    NR=native_rows(allms,forms,stride)
    for m in allms[::max(1,len(allms)//7)][:7]:
        check=Counter()
        for z,f in beta(m,words):
            for a,b in ((0,3),(1,2)):
                for j,F0 in enumerate(forms):
                    for u,v,c in F0:
                        k=shrink(z,8*a+u,8*b+v)
                        if k and (k[0]*2654435761&0xffffffff)%stride==0:check[j,k[0]]+=f*c*k[1]
        assert {(j,k):c for (j,k),c in check.items() if c}=={(j,k):c for k,j,c in struct.iter_unpack('<Iii',NR[m])}
'''+text[start:]
    a=text.index('            for z,f in beta(m,words):',text.index('        A=defaultdict(Counter)'))
    b=text.index('        store_local(A,rows)',a)
    text=text[:a]+'''            for key,j,c in struct.iter_unpack('<Iii',NR[m]):B[j,key][i]+=c
'''+text[b:]
    text=text.replace('base=reduce_rows([x.copy() for x in rows.values()],N,P)','base=fast_reduce(list(rows.values()),N,P)').replace('post=reduce_rows(list(rows.values())+list(wrows.values()),N,P)','post=fast_reduce(list(rows.values())+list(wrows.values()),N,P)')
    env=dict(globals());exec(text,env);r=env['calc'](tag,l,P,stride)
    data=dict(prime=P,stride=stride,input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),ROOT/'EightCubicWard.cs',ROOT/'EightCubicWard.exe',ROOT/'eight_cubic_polarizations.py',ROOT/'eight-cubic-label-word.json')},result=r)
    if save:(ROOT/f'eight-fast-{tag}-{l}-{P}-{stride}.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':go('--save' in sys.argv,sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]))
