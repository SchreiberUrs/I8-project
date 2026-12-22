"""Targeted positive orbit graphs with concentrated surplus momentum powers."""
from B9_ten_raw import *
def rare(n,seed=733519):
    m=10;r=Random(seed);quads={a:i for i,a in enumerate(edges(m))};fives={a:i for i,a in enumerate(combinations(range(m),5))}
    results=[];seen=set()
    while len(results)<n:
        shape=r.randrange(3);ts=r.sample(range(m),3)
        if shape==1:ts[2]=ts[0]
        if shape==2:ts=[ts[0]]*3
        cnt=Counter(ts);d=[2-cnt[i]//2 for i in range(m)];ex=24-sum(d)
        profiles={4:[(4,),(3,1),(2,2),(2,1,1)],5:[(5,),(4,1),(3,2),(3,1,1),(2,2,1)]}
        z=r.choice(profiles[ex]);places=r.sample(range(10),len(z))
        for i,v in zip(places,z):d[i]+=v
        required=[i for i in range(10) for j in range(max(0,d[i]-4-int(i<5)))]
        if len(required)>3:continue
        heads=required+[r.randrange(m) for _ in range(3-len(required))];r.shuffle(heads)
        if any(i==j for i,j in zip(ts,heads)) or len(set(zip(ts,heads)))!=3:continue
        rem=[x-int(i<5)-heads.count(i) for i,x in enumerate(d)]
        if min(rem)<0 or max(rem)>4:continue
        es=[]
        for left in range(4,0,-1):
            forced=[i for i,v in enumerate(rem) if v==left];opts=[i for i,v in enumerate(rem) if 0<v<left];r.shuffle(opts)
            if len(forced)>4 or len(forced)+len(opts)<4:break
            q=tuple(sorted(forced+opts[:4-len(forced)]));es.append(q)
            for i in q:rem[i]-=1
        if any(rem):continue
        dots=[v for pair in zip(ts,heads) for v in pair];marks=list(dict.fromkeys(dots));k=len(marks);un=[i for i in range(m) if i not in marks]
        parity=lambda i:tuple(j for j,s in enumerate([tuple(range(5))]+es) if i in s)
        if any(len(v)%2 and c>1 for v,c in Counter(parity(i) for i in un).items()):continue
        order=marks+sorted(un,key=parity);ix={v:i for i,v in enumerate(order)};frame=lambda e:tuple(sorted(ix[i] for i in e))
        g=tuple([k,fives[frame(range(5))]]+sorted(quads[frame(e)] for e in es)+[ix[v] for v in dots])
        if g not in seen:results.append(g);seen.add(g)
    return results
def tailtag(tag):return 'B9-ten-rare-1100-'+tag.removeprefix('B9-basis10-7600-')
def run(specs):
    g=rare(1100)
    for s,lab in specs:
        tag=f'B9-basis10-7600-{s}'+(f'-L{lab}' if lab else '')
        z=native(*spec(s,lab),g,tailtag(tag));print(tag,z.shape,flush=True)
if __name__=='__main__':run([tuple(map(int,x.split(','))) for x in sys.argv[1:]])

