"""Classify one-flag measurements of a+b+c with nonzero scale over Q."""
from A0010_Qgeom import fmpq_mpoly_ctx
from A0010_residual import flags,controls
import json
def main():
    controls()
    R=fmpq_mpoly_ctx.get(('a','b','d','e','x','y'))
    a,b,d,e,x,y=R.gens()
    def cp(v):return -v[1],v[0],v[1]-v[0]
    def Q(u,v):return sum(i*j for i,j in zip(cp(u),cp(v)))
    def C(u,v,w):return sum(i*j*k for i,j,k in zip(cp(u),cp(v),cp(w)))
    A=(a,b);B=(x,y);D=(d,e)
    assert Q(B,B)*Q(D,D)-Q(B,D)**2==3*(x*e-y*d)**2
    I1=Q(A,D)*Q(B,B)*Q(D,D);I3=Q(A,D)*Q(B,D)**2
    assert I1-I3==3*Q(A,D)*(x*e-y*d)**2
    I2=Q(A,B)*Q(B,D)*Q(D,D)
    assert I2-I3==3*Q(B,D)*(a*e-b*d)*(x*e-y*d)
    assert C(D,D,D)==3*d*e*(d-e)
    assert C(A,D,D)==a*e*(2*d-e)+b*d*(d-2*e)
    ans=(d*(2*e-d),e*(2*d-e))
    assert C(ans,D,D)==0 and Q(ans,D)==(d+e)*(2*d-e)*(2*e-d)
    assert ans[0]*e-ans[1]*d==3*d*e*(e-d)
    d0,e0=1,3
    A0=(d0*(2*e0-d0),e0*(2*d0-e0))
    v=flags([(d0,e0),(1,4),A0,(d0,e0)])
    assert A0==(5,-3) and v==[-3920,-3920,-3920,0]
    from A0010_modcut import four,mass
    from A0010_rank_batch import XI
    lv=four((XI[0],1),(1,3));rv=four((XI[3],1),(1,3+x))
    assert mass(lv,rv)==mass(rv,lv)==3*x
    return dict(exceptional_external_mass='3 epsilon at all five angular roots',Gram_determinant='3 det(B,D)^2',necessary_collision='B proportional to D',
                differences=['I1-I3 = 3 Q(A,D) det(B,D)^2','I2-I3 = 3 Q(B,D) det(A,D) det(B,D)'],
                regular_away_from_three_hard_directions='d e (d-e) nonzero',
                A_direction=['d(2e-d)','e(2d-e)'],Q_AD='(d+e)(2d-e)(2e-d)',
                selected_evaluation=v,minimal_external_collisions=1)
if __name__=='__main__':print(json.dumps(main(),indent=2))
