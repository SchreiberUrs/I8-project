"""All auxiliary grades for the seven-field scalar normal socle and its stabilizer."""
from itertools import product
from math import prod
from B4_seven_label_bound import invariant

def bott_constants(weight):
    rho = (5, 3, 1)
    shifted = tuple(2*v+r for v,r in zip(weight,rho))
    values = []
    for signs in product((1,-1), repeat=3):
        mu = sorted((s*x for s,x in zip(signs,shifted)), reverse=True)
        q = sum(x < 0 for x in mu) + sum(mu[i]+mu[j] < 0 for i in range(3) for j in range(i+1,3))
        values.append(3*q+(sum(mu)-sum(rho))//2)
    return values

def dim_b2(a,b):
    return (2*a+3)*(2*b+1)*(a-b+1)*(a+b+2)//6

def main():
    checks = []
    for e,weight in [(11,(1,0,0)),(12,(0,0,0))]:
        required = e-4+3
        values = bott_constants(weight)
        assert required not in values and (e-4)%3 != 0
        checks.append((e,weight,required,values))
    assert invariant((8,8,1,1))[0] == 41
    dims = [dim_b2(a,1) for a in range(1,9)]
    assert sum(dims) == 2376
    return checks,dims
if __name__ == '__main__':
    print(main())
