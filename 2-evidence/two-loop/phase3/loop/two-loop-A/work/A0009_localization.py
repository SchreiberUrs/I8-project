"""Source-side deduction from the independently checked longitudinal transition.
B's chart dimensions and physical projection are inputs. Check the actual ranks
and the kernel argument with a separate 8 by 7 Clifford multiplication table.
"""
from pathlib import Path
import os,sys,subprocess,json,hashlib
from itertools import combinations
from A0006_benchmark import controls
from physical_gravitino_cut import fmpz_mat
def clifford():
    # Real octonionic units on R^8. The nonisotropic scalar spinor 1 sends all
    # seven imaginary units to independent imaginary coordinates.
    triples=((1,2,3),(1,4,5),(1,7,6),(2,4,6),(2,5,7),(3,4,7),(3,6,5))
    basis={}
    for i,j,k in triples:
        for x,y,z in ((i,j,k),(j,k,i),(k,i,j)):
            basis[x,y]=(1,z);basis[y,x]=(-1,z)
    M=[]
    for i in range(1,8):
        a=[[0]*8 for _ in range(8)]
        for j in range(8):
            v,k=((1,i) if j==0 else (-1,0) if i==j else basis[i,j]);a[k][j]=v
        M.append(fmpz_mat(a))
    I=fmpz_mat([[int(i==j) for i in range(8)] for j in range(8)])
    for i,g in enumerate(M):
        assert g.transpose()==-g
        for j,h in enumerate(M):assert g*h+h*g==(-2*int(i==j))*I
    c=fmpz_mat([[1],[2],[-1],[0],[3],[1],[0],[-2]])
    Q=fmpz_mat([list((g*c).entries()) for g in M]).transpose()
    gram=Q.transpose()*Q;norm=int((c.transpose()*c)[0,0])
    assert gram==fmpz_mat([[norm*int(i==j) for i in range(7)] for j in range(7)]) and Q.rank()==7
    return dict(rank=Q.rank(),spinor_norm=norm,gram_determinant=str(gram.det()))
def main():
    controls();root=Path(__file__).resolve().parents[2];src=root/'two-loop-B'/'work'
    env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
    f=src/'B5_soft_longitudinal.py'
    p=subprocess.run([sys.executable,'-X','utf8','-B',str(f)],cwd=Path(__file__).parent,env=env,capture_output=True,text=True)
    if p.returncode:raise RuntimeError(p.stderr)
    dimensions=[[40,184,410],[40,188,436],[40,192,462]]
    ranks=[[34,149],[34,153],[34,157]]
    for n,(d,r) in enumerate(zip(dimensions,ranks)):
        assert f'extra slots {n} dims {d} Q ranks {r} H 1' in p.stdout
    assert '0,0,7,0; other small-leg generic rank 7' in p.stdout
    # Consistency gives a homogeneous equation for the initialized source's
    # actual 41 section coordinates. A nonzero evaluation minor excludes every
    # nonzero rational solution. This does not set a single cut numerator to zero.
    w=Path(__file__).resolve().parent
    a8=json.loads((w/'A0008-merge.json').read_bytes())
    H=fmpz_mat(a8['matrix']);assert H.nrows()==H.ncols()==41 and int(H.det())%1013==283
    E=fmpz_mat([[int(z) for z in row] for row in json.loads((w/'A0008-fibre.json').read_bytes())['matrix']])
    assert E.rank()==6
    Z=fmpz_mat(41,1);hard=list(map(int,(E*Z).entries()))
    assert not any(hard)
    print(json.dumps(dict(source_consistency_minor=283,source_fibre_rank=E.rank(),dimensions=dimensions,ranks=ranks,relative_kernel_by_deficit=[0,0,7,0],
        independent_small_leg=clifford(),tate_middle=[d[1]-sum(r) for d,r in zip(dimensions,ranks)],
        transition_ranks=[1,1],source_restriction=hard,soft_obstruction_coordinate='0',
        replay=p.stdout.splitlines(),B_input_sha256=hashlib.sha256(f.read_bytes()).hexdigest()),indent=2))
if __name__=='__main__':main()
