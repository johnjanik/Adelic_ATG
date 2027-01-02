"""Independent finite matrix checks. The directed certificates do not use these samples."""
import csv
import numpy as np
from scipy.optimize import brentq, root
from scipy.linalg import expm
from marks import D, LAMBDA
from math import pi, acos

s = 140
a = 2*float(LAMBDA[0])*s
mu = -5/13
omega = np.exp(2j*pi/3)
pauli = np.array([[[0,1],[1,0]], [[0,-1j],[1j,0]], [[1,0],[0,-1]]])
seed = np.eye(2)+mu*pauli[2]


def save(name, columns, rows):
    with open(name+".csv","w",newline="") as f:
        out = csv.writer(f,lineterminator="\n")
        out.writerow(columns.split())
        for row in rows:
            out.writerow([format(float(x),'.10g') for x in row])


def matrix(u,z):
    H = np.array([[z,u.conjugate()],[u,-z]])
    U = expm(1j*a/2*H)
    return U@seed@U.conj().T


def bloch_log(d):
    v, B = np.linalg.eigh(d)
    K = (B*np.log(v))@B.conj().T
    return np.einsum('ijk,kj->i',pauli,K).real/2


def anonymous():
    k,l,h,_,lo,hi = np.loadtxt("marks.csv",skiprows=1,delimiter=",").T
    c = (lo+hi)/(2*D)

    def three(x):
        return np.array([c@np.sin(k*x[0]+l*x[1]+2*j*pi*h/3) for j in range(3)])

    def kernel(v,sign):
        u = 1j*(1+np.exp(1j*v[0]))
        d = sum(matrix(u*omega**(-sign*j), z) for j,z in enumerate(three(v[1:])))/3
        return bloch_log(d)

    sol = root(lambda x: np.diff(three(x)),[2.9044,.77865],tol=1e-12)
    assert np.linalg.norm(sol.fun)<1e-11
    z0 = three(sol.x)[0]
    f = brentq(lambda f: matrix(f,z0)[0,0].real-1,.8,1.3)
    v = np.r_[2*acos(f/2),sol.x]
    print("finite linked node: x3, x5, f, z",*("%.8f"%x for x in [*sol.x,f,z0]))
    matrices = []
    rows = []
    step = 1e-5
    for sign in (1,-1):
        assert np.linalg.norm(kernel(v,sign)) < 1e-11
        J = np.array([(kernel(v+step*e,sign)-kernel(v-step*e,sign))/(2*step)
                      for e in np.eye(3)]).T
        rows.append([sign,np.linalg.det(J),*np.linalg.svd(J,compute_uv=False)])
        matrices.append(J)
    J,K = matrices
    assert np.linalg.det(J)*np.linalg.det(K)<0
    assert np.linalg.norm(J.T@J-K.T@K)<1e-10
    save("linked","sign determinant speed1 speed2 speed3",rows)
    circle = []
    for t in np.linspace(0,2*pi,181):
        q = np.array([0.,np.cos(t),np.sin(t)])
        circle.append([t,*(J@q)[:2],*(K@q)[:2]])
    save("winding","angle x_plus y_plus x_minus y_minus",circle)
    for i in (1,3):
        z = np.array([p[i]+1j*p[i+1] for p in circle])
        change = np.diff(np.unwrap(np.angle(z))).sum()/(2*pi)
        assert abs(abs(change)-1)<1e-10
        print("signed transverse turn", round(change))


def speeds():
    k, _, _, parity, lo, hi = np.loadtxt("marks.csv",skiprows=1,delimiter=",").T
    coef = (lo+hi)/(2*D)
    z0 = brentq(lambda z: z*z+np.cos(a*np.sqrt(1+z*z)),.060,.075)
    w = np.sqrt(1+z0*z0)
    prefactor = abs(mu)*2*z0/(w*w)*(1-a*np.sin(a*w)/(2*w))
    rows = []
    for j in [0,1]:
        q = coef*(-1)**(j*parity)
        t = brentq(lambda t: q@np.sin(k*t)-z0,-pi/2,pi/2)
        slope = (k*q)@np.cos(k*t)
        assert slope > 0
        rows.append([j,t,slope,prefactor*slope])
    save("sections","x2_over_pi root slope modular_speed",rows)
    print("finite speed ratio",format(rows[1][3]/rows[0][3],".8f"))


def overlap():
    p = np.exp(2j*pi*np.arange(40)/40)
    h = (p[:,None]+p[None,:]).ravel()
    z = np.linspace(0,.57,51)[:,None]
    rows = []
    for f in np.linspace(0,2,101):
        x = abs(f+h)**2
        w = np.sqrt(x+z*z)
        longitudinal = (1-x*a*a/2*np.sinc(w*a/(2*pi))**2).mean(axis=1)
        assert longitudinal.max() < -.13
        rows.append([f,longitudinal.min(),longitudinal.max()])
    save("averages","f min max",rows)
    print("sampled overlap polarization bound checked")


if __name__=="__main__":
    anonymous()
    speeds()
    overlap()
