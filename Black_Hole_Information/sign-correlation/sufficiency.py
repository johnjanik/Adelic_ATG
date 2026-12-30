"""Verify the one-site and unlabelled pulse tests on all clean clocks."""
import sympy as sp
from core import *


def symbolic():
    x=sp.Symbol('x',positive=True)
    B=sp.Matrix([[1,x**3],[x**3,1]])
    C=sp.Matrix([[1,-x**3],[-x**3,1]])
    v=sp.Matrix([x,x**2])
    c=B.inv()*v
    assert sp.factor(c[0]-x*(1-x**4)/(1-x**6))==0
    assert sp.factor(c[1]-x**2*(1-x**2)/(1-x**6))==0
    y=C*c
    assert sp.factor(y[0]/x+y[1]/x**2-2*(1-x**2)*(1-x**4)/(1-x**6))==0
    print('Exact two-orientation test and complementary ratios verified.')


def classification():
    results=[]
    for r,H,pi in pairs():
        stable=good(pi)
        active=sign_test(pi,all_signs[0])
        assert stable==all(sign_test(pi,b) for b in bits(r))
        assert stable==all(sign_test(pi,b) for b in all_signs)
        assert stable==all(sign_test(pi,b) for b in all_signs[1:]*all_signs[0])
        if coordinate(H):
            assert stable==active
        if r==4:
            assert active==stable
        else:
            assert active==(all(h.bit_count()%2==0 for h in H) or H<={0,31})
        val=~np.equal.outer(pi,pi)
        F=(.2**D)*(~val)
        R=(F*mix)@np.linalg.inv(F)
        residual=np.max(abs(R[overlap<4]))
        assert stable==(residual<1.e-12)
        results.append([r,name(r,H),int(coordinate(H)),int(stable),int(active),
                        sum(sign_test(pi,b) for b in all_signs),f'{residual:.10g}'])
    write('classification','bits subgroup coordinate preserves_signs pivot_sufficient sufficient_sites mixed_residual',results)
    for r in (4,5):
        group=[z for z in results if z[0]==r]
        passed=sum(z[3] for z in group)
        pivot=sum(z[4] for z in group)
        false=sum(z[4]-z[3] for z in group)
        print(r,'bits:',len(group),'cases,',passed,'preserve,',pivot,'pass pivot,',false,'false positives.')
        assert false==(0 if r==4 else 66)
    print('The unlabelled site experiment classifies all 441 cases.')


def checks():
    rows=[]
    for r,H,pi in pairs():
        x=.2
        T,L=arrays(x,pi)
        T/=n
        L/=n
        F,G=matrix_log(T),matrix_log(L)
        K=F-G
        # A diagonal involution leaves the spectral part of relative entropy unchanged.
        def loss(s):
            t=np.repeat(s,4)
            e=1-np.outer(t,t)
            ans=np.sum(e*(T*F-L*G))
            assert abs(ans-np.sum(e*T*K))<2.e-13
            assert ans>=-2.e-13
            return ans
        signed=np.array([loss(s) for s in bits(r)])
        pivot=loss(all_signs[0])
        U=T*extend(mix)
        V=L*extend(mix)
        averaged=np.sum(U*(matrix_log(U)-F))-np.sum(V*(matrix_log(V)-G))
        d=extend(address(r))
        curvature=np.sum(2*d*K**2)/(n*r)
        assert (averaged<1.e-12)==good(pi)
        assert (curvature<1.e-12)==good(pi)
        assert (pivot<1.e-12)==sign_test(pi,all_signs[0])
        assert all((v<1.e-12)==sign_test(pi,s) for v,s in zip(signed,bits(r)))
        rows.append([r,name(r,H),*[f'{k:.10g}' for k in (signed.mean(),pivot,averaged,curvature)]])
    write('gaps','bits subgroup mean_gap pivot_gap mixed_gap curvature',rows)
    print('At x=1/5 the entropy gaps and initial curvature agree with every exact classification.')


if __name__=='__main__':
    symbolic()
    classification()
    checks()
