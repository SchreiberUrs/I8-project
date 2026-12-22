"""Route two independent signed physical and ghost tensor words at rank three and pool their exact residues."""
from inspect import getsource
import A0021_rank4_period as ref
src=getsource(ref.main).replace('rank in (4,5)','rank==3').replace('if n<10 or rank==5:','if n<=10:')
ctx=ref.__dict__.copy();exec(compile(src,__file__,'exec'),ctx)
if __name__=='__main__':ctx['main']()

