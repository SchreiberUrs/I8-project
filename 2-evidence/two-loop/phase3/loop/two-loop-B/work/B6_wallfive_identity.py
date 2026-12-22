"""The bidegree-(0,0) part of the homogeneous five-body GX wall coefficient."""
from B6_gx_wallfive import coeff
from A0010_sew import M
from itertools import product
def run():
    # After clearing four Parke-Taylor denominators the assertion has
    # bidegree (8,8) in the two normalized soft dotted spinors.
    xs=range(2,11);ys=range(13,22)
    for x,y in product(xs,ys):assert coeff(((1,x),(1,y)))[4]==4
    l,t=M.m.frame(4,73);val=M.m.f4(t,l,1)
    ratio=(M.m.br(l[0],l[1])/M.m.br(t[2],t[3]))**4
    print('81 determining rational pairs, central leading coefficient +4. Four-point R4 factor',val/ratio)
if __name__=='__main__':run()

