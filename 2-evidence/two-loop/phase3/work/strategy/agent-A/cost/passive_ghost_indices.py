"""Count directed ghost words when adjacent passive spin-ghost fluxes must have nonzero determinant."""
from collections import Counter
from functools import cache
from itertools import product
from time import process_time
import json
from joint_upper_currents import COST,ULTRA,read,check_stop
from clebsch_colored_words import group,species,word_count,colours
def index(n,hards,pen):
    k=n+2-pen;out=Counter();orig=Counter();unfiltered=Counter()
    for perm,rev,number in group('F')[0]:
        for l0 in range(k+1):
            for l1 in range(k-l0+1):
                ll=(l0,l1,k-l0-l1)
                if any(ll[i]!=ll[v] for i,v in enumerate(perm)):continue
                act=[1,0] if rev else [0,1];path=[];p=2
                for z in ll:path.append(tuple(range(p,p+z)));p+=z
                for i,ps in enumerate(path):act.extend(path[perm[i]][::-1] if rev else path[perm[i]])
                fix=[i for i,v in enumerate(act) if i==v];base=[0,0]+[1]*k
                for extra in fix if pen else (None,):
                    cap=base.copy()
                    if extra is not None:cap[extra]+=1
                    places=[j for j in fix if cap[j]]
                    for A,B in product(places,repeat=2):
                        if A==B and cap[A]!=2:continue
                        neutrals=cap.copy();neutrals[A]-=1;neutrals[B]-=1
                        marks=['N'*v+('A' if i==A else '')+('B' if i==B else '') for i,v in enumerate(neutrals)]
                        ps=tuple(tuple(marks[i] for i in u) for u in path)
                        ways=species('F',perm,rev,ps,marks[0],marks[1],hards)
                        if not ways:continue
                        pairs={tuple(sorted((x,y))) for seq in path[1:] for x,y in zip(seq,seq[1:]) if marks[x]==marks[y]=='N'}
                        support=set(x for edge in pairs for x in edge);assert len(support)==2*len(pairs)
                        oldpairs=pairs.copy();cyclepairs=[]
                        while pairs:
                            first=min(pairs);e=first;d=0
                            while e in pairs:
                                pairs.remove(e);d+=1;e=tuple(sorted((act[e[0]],act[e[1]])))
                            assert e==first
                            u,v=first
                            for j in range(d):u,v=act[u],act[v]
                            assert (u,v)==first
                            cyclepairs.append(d)
                        comp=tuple(sorted(cyclepairs));free=[];seen=set()
                        for i,count in enumerate(neutrals):
                            if not count or count==2 or i in seen or i in support:continue
                            j=i;d=0
                            while j not in seen:seen.add(j);d+=1;j=act[j]
                            assert j==i;free.append(d)
                        options=[((),12*number)] if 2 not in neutrals else [((1,1),6*number),((2,),6*number)]
                        # In the all-form bare tester, B19's complete spinor-ghost exchange
                        # on an empty physical C line vanishes, including its unlike-color pairs.
                        kill=int(n==8 and hards=='CC' and not pen and not path[0] and not marks[0] and not marks[1])
                        assert kill<=ways
                        for more,mul in options:
                            d=tuple(sorted(tuple(free)+more));t=tuple(sorted(d+comp+comp))
                            orig[t]+=mul*ways;unfiltered[d,comp]+=mul*ways
                            out[d,comp]+=mul*(ways-kill)
    assert all(sum(k)==n for k in orig)
    return orig,out,unfiltered
def main():
    st=process_time();raw=read(ULTRA/'clebsch-colored-word-index.json')['indices'];out={}
    for tag,v in sorted(raw.items()):
        check_stop();n,h,pen=map(int,tag.split(','));hards='C'*(2-h)+'H'*h
        orig,new,uncut=index(n,hards,pen);prior=Counter()
        for t in v[1:3]:
            for k,z in t.items():prior[tuple(map(int,k.split(',')))]+=z
        assert orig==prior,(tag,orig,prior)
        assert all(sum(f)+2*sum(p)==n for f,p in new)
        def row(t):return [[f,p,v] for (f,p),v in t.items() if v]
        out[tag]=dict(filtered=row(new),pair_only=row(uncut),unrestricted_labelled=word_count(orig,(1,)*n))
        species.cache_clear()
    check_stop();(COST/'passive-ghost-indices.json').write_text(json.dumps(dict(tables=out,cpu_s=process_time()-st),separators=(',',':'))+'\n','ascii')
    print('archive index comparisons',len(out),'CPU',process_time()-st,flush=True)
if __name__=='__main__':main()
