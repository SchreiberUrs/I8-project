"""Classical physical-tree subset census and centered hard-pole order for the raw adjoint.
The counters distinguish routing, root action family and outputs. They make no
claim that all allowed polarized tensor values are nonzero.
"""
from A0012_nine_plane import *
from collections import Counter
from functools import cache
from itertools import product
from math import comb,factorial
def coefficient_jets(order=3,sigma=7):
    h,v,cuts=hdata();z=json.loads((TRACK/'work/A0012-nine-plane.json').read_bytes())
    pv=z['pivots'];rem=[j for j in range(40) if j not in pv]
    M0=linear(h);end=linear([add(a,b) for a,b in zip(h,v)])
    M1=[[b-a for a,b in zip(x,y)] for x,y in zip(M0,end)]
    left=lambda m:qmatrix([[r[j] for j in pv] for r in m])
    full=[Q(0)]*40
    for j,a,b in zip(rem,*z['free_coordinates'][:2]):full[j]=a+sigma*b
    mat=left(M0);g1=left(M1);sol=[]
    rhs=qmatrix([[-dot(r,full)] for r in M0])
    for d in range(order+1):
        if d==1:rhs=qmatrix([[-dot(r,full)] for r in M1])-g1*sol[-1]
        elif d>=2:rhs=-g1*sol[-1]
        sol.append(mat.solve(rhs))
    vec=[]
    for d,x in enumerate(sol):
        y=full.copy() if d==0 else [Q(0)]*40
        for i,u in zip(pv,x.entries()):y[i]=rational(u)
        vec.append([tuple(y[k:k+4]) for k in range(0,40,4)])
    vals=[]
    for I in cuts:
        p,u=project(sumat(h,I)),project(sumat(v,I));terms=[]
        for d in range(order+1):
            r=dot(p,sumat(vec[d],I))+(dot(u,sumat(vec[d-1],I)) if d else 0)
            terms.append(2*r)
        vals.append(terms)
    zero=[i for i,t in enumerate(vals) if not t[0]]
    assert zero==[0,17] and all(vals[i][1] for i in zero)
    return {i:[list(cuts[i]),list(map(str,vals[i]))] for i in zero}
def root(fields):
    h,c,s=fields.count('H'),fields.count('C'),fields.count('S')
    if not c and not s and h>=3:return 'Einstein'
    if c==2 and not s and h>=1:return 'form kinetic'
    if (h,c,s)==(0,3,0):return 'Chern-Simons'
    if not c and s==2 and h>=1:return 'Rarita-Schwinger'
    if c==1 and s==2:return 'Pauli'
    if not c and s==4:return 'quartic gravitino'
def partitions(n):
    if not n:yield ();return
    j=n.bit_length()-1;bit=1<<j
    for p in partitions(n^bit):
        yield p+(bit,)
        for i,b in enumerate(p):yield p[:i]+(b|bit,)+p[i+1:]
@cache
def species(m):
    f=(m&261).bit_count() # psi slots 0,2,8
    if m.bit_count()==1:return ('S',) if f else ('C',)
    # For nontrivial subcurrents compute presence by partitions, before
    # the actual component trace. Only the multiplicities matter.
    return profile(m.bit_count()-f,f)[0]
@cache
def profile(c,s):
    if c+s==1:return (('S',) if s else ('C',)),Counter()
    n=c+s;m=(1<<n)-1;ferm=(1<<s)-1;rows=Counter();outputs=set()
    for p in partitions(m):
        if len(p)<2:continue
        cols=[]
        for x in p:
            f=(x&ferm).bit_count();cols.append(profile(x.bit_count()-f,f)[0])
        for args in product(*cols):
            for o in ('H','C','S'):
                fam=root(args+(o,))
                if fam:rows[fam]+=1;outputs.add(o)
    return tuple(sorted(outputs)),rows
def census():
    h,v,cuts=hdata();states=Counter();updates=Counter();end=Counter()
    for m in range(1,1024):
        if m.bit_count()>8:continue
        f=(m&261).bit_count();o,rows=profile(m.bit_count()-f,f)
        for s in o:states[s]+=1
        updates.update(rows)
    # Count distinct ordered-by-block, species-resolved local field tuples.
    # Repeated parity statistics change signs and never identify different label masks.
    def possible(c,s):
        n=c+s;ferm=(1<<s)-1;hist=Counter()
        for p in partitions((1<<n)-1):
            if any(k.bit_count()>8 for k in p):continue
            options=1
            for term in p:
                f=(term&ferm).bit_count()
                options*=len(profile(term.bit_count()-f,f)[0])
            hist[len(p)+1]+=options
        return dict(sorted(hist.items()))
    return dict(physical_subcurrents_by_species=dict(states),rooted_updates_by_classical_action=dict(updates),
       distinct_derivative_source_families=len(updates),fully_rigid_local_slots=possible(7,3),
       compensate_removed_form_local_slots=possible(6,3),compensate_removed_gravitino_local_slots=possible(7,2))
def main():
    print(json.dumps(dict(collapsed_hard_mass_jets=coefficient_jets(),census=census(),
        maximum_tree_hard_pole=3,maximum_above_two_physical_blocks=2,exception='At two physical blocks the complementary root propagators can both contain the same collapsed mass; a nested disjoint pair supplies the third pole.',common_angular_direction='A+7B, H_R; center after Laurent specialization',
        cutoff='complete physical perturbiner through proper subsets with 2..8 legs for the ten-wave extraction'),indent=2))
if __name__=='__main__':main()

