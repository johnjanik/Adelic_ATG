"""Generate the local and joint modular closures by exact matrix arithmetic."""
import sympy as sp
from blocks import words, ports, labels, write

n=len(words)
orientation={S:sorted((i for i,s in enumerate(ports) if s==S),
                      key=lambda i:words[i]&1) for S in labels}


def analytic():
    x=sp.symbols('x',positive=True)
    J=sp.Matrix([[0,1],[1,0]])
    D=sp.eye(2)+x**3*J
    r=x/(1-x+x*x)
    s=x/(1+x+x*x)
    for d in (1,2):
        R=(x**d*sp.eye(2)+x**(3-d)*J)*D.inv()
        assert (R*sp.ones(2,1)-r*sp.ones(2,1)).applyfunc(sp.factor)==sp.zeros(2,1)
        v=sp.Matrix([1,-1])
        assert (R*v-(-1)**(d-1)*s*v).applyfunc(sp.factor)==sp.zeros(2,1)
    assert sp.factor(r-s-2*x*x/(1+x*x+x**4))==0
    print('Both parity bridge eigenvalues verified symbolically.')


def matrices(x):
    F=sp.Matrix(n,n,lambda a,b:x**((words[a]^words[b]).bit_count()//2))
    ports_flat=[j for S in ports for j in S]
    T=sp.Matrix(80,80,lambda i,j:F[i//4,j//4]*(1 if ports_flat[i]==ports_flat[j] else x))
    # The matrices are scaled by 80 before compression.
    ready=list(range(0,80,4))
    assert T.extract(ready,ready)==F
    inv=F.inv()
    arrows=[]
    for hit in range(1,6):
        positions=[i for i,j in enumerate(ports_flat) if j==hit]
        B=T.extract(positions,ready)*inv/x
        assert B==sp.Matrix(len(positions),n,lambda i,j:int(positions[i]//4==j))
        arrows.append(B.T*B)
    for S in labels:
        P=sp.eye(n)
        for j in S[1:]:
            P=P*arrows[j-1]
        assert P==sp.diag(*[int(i in orientation[S]) for i in range(n)])
    print('Recovered all five ready arrows and all ten list projections at x =',x)
    return F


def bridges(F,x):
    rows=[]
    even=(sp.ones(2))/2
    odd=sp.eye(2)-even
    a=x/(1-x+x*x)
    b=x/(1+x+x*x)
    for S in labels:
        for R in labels:
            if S==R:
                continue
            i,j=orientation[S],orientation[R]
            K=F.extract(i,j)*F.extract(j,j).inv()
            P=(K*K.T-b*b*sp.eye(2))/(a*a-b*b)
            assert P==even
            assert P*K/a==even
            sign=(-1)**(2-len(set(S[1:])&set(R[1:])))
            assert (sp.eye(2)-P)*K/b==sign*odd
            rows.append([x,''.join(map(str,S[1:])),''.join(map(str,R[1:])),
                         K[0,0],K[0,1],a,sign*b])
    # 16 port units per ordered list pair, with two orthogonal parities.
    assert len(rows)==90 and (len(rows)+10)*16*2==3200
    print('Verified 90 bridges and the two parity systems of 40 by 40 matrix units.')
    return rows


if __name__=='__main__':
    analytic()
    rows=[]
    for x in [sp.Rational(1,9),sp.Rational(1,3),sp.Rational(4,5)]:
        rows.extend(bridges(matrices(x),x))
    write('bridges','x from_list to_list diagonal off_diagonal even odd',rows)
