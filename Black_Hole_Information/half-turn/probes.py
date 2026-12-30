"""Coherent probes of the unpinched relative clock. Verify the two planes and the all-time bound."""
import numpy as np
import sympy as sp
from corner import bases, matrices, power
from ports import write


def planes():
    words, masks, d, same = bases()
    signs = np.array([(1 if 0 in a else -1) for a in words])
    ids = np.array(masks).reshape(-1)
    same_port = np.equal.outer(ids,ids).astype(int)
    ready = (ids == 0).astype(int)
    basis = [np.column_stack([ready,1-ready])*z.repeat(4)[:,None]
             for z in (np.ones(20,dtype=int),signs)]
    x = sp.Symbol('x',real=True)
    f = 1+9*x+9*x**2+x**3
    m = (1-x)*(1+4*x+x**2)
    h = 1-x**2
    for P,a,b in zip(basis, (f,m), (f-4*x*(1+x),m)):
        # Matrices on the unnormalized vectors r and p (relative length sqrt(3)).
        R = sp.Matrix([[a,3*x*a],[x*a,3*x*a+(1-x)*b]])
        S = sp.diag(a,b)
        for k in range(5):
            D = np.kron((d == k).astype(int),np.ones((4,4),dtype=int))
            E = np.kron((d == k-1).astype(int),np.ones((4,4),dtype=int))
            T = D*same_port+E*(1-same_port)
            L = D*same_port
            for M,B in ((T,R),(L,S)):
                X = np.array(B.applyfunc(lambda e: sp.expand(e).coeff(x,k))).astype(int)
                assert np.array_equal(M@P,P@X)
    g = f*f-f*h+h*h
    assert sp.expand((4*x*h-2*x*f)**2+12*x*x*f*f-16*x*x*g) == 0
    assert sp.expand((2*f-h)**2+3*h*h-4*g) == 0
    print('Both two-dimensional planes invariant. All matrix coefficients verified exactly.')
    return [P/np.sqrt([20,60]) for P in basis]


def bound(x):
    h = 1-x*x
    f = 1+9*x+9*x*x+x**3
    B = np.sqrt(3)*h/(2*np.sqrt(f*f-f*h+h*h))
    return B, ((np.sqrt(1+8*B)-1)/4)**2


def tests():
    plus, minus = planes()
    r, s = plus[:,0], minus[:,0]
    H = np.array([.5,-np.sqrt(3)/2])
    sign = np.repeat([1 if 0 in w else -1 for w in bases()[0]],4)
    assert np.array_equal(sign[:,None]*minus,plus)
    def td(u,v):
        return np.sqrt(max(0.,1-abs(np.vdot(u,v))**2))
    rows = []
    total = 0
    for x in (.0001,.001,.01,.05,.1,.2,.4,.5,.7,.8,.9,.95):
        T,L = matrices(x,'full')
        w = np.log1p(4*x/(1-x))
        a,b = np.linalg.eigvalsh(plus.T@T@plus)
        nu = np.log(b/a)
        B, eps = bound(x)
        for f in (0., .1, .25, .5, .75, 1., 1.5, 2., 2.7, 3., 5., 7.):
            t = np.pi*f/w
            V = power(T,t)@power(L,t).conj().T
            u,v = V@r,V@s
            err = td(u,plus@H)
            exact = np.sqrt(1-.25*np.cos(nu*t/2)**2-(1-B*B)*np.sin(nu*t/2)**2)
            q = abs(s@v)**2
            assert abs(err-exact) < 2.e-9 and err >= B-2.e-9
            assert abs(q-(5+3*np.cos(w*t))/8) < 2.e-9
            assert abs(td(v,minus@H)**2-(q-.25)) < 2.e-9
            assert td(u,sign*v)+np.sqrt(max(0.,q-.25)) >= B-2.e-7
            total += 1
            if f == 1.:
                rows.append([x,*[f'{k:.12g}' for k in (w,nu,B,eps,err,td(u,sign*v))]])
        # The best positive-probe overlap really occurs at a half turn of its own clock.
        t = np.pi/nu
        assert abs(td(power(T,t)@power(L,t).conj().T@r,plus@H)-B) < 2.e-9
    write('probes','x odd_rate even_rate even_floor free_phase_floor even_at_odd_half contrast_at_odd_half',rows)
    print(total,'full clock probe pairs checked. Twelve exact positive-probe minima attained.')
    print('Limiting all-phase lower bound:',format(bound(0)[1],'.12f'))


if __name__ == '__main__':
    tests()
