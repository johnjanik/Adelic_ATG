"""A two-triple implementation with controlled excursions from allowed lists."""
from math import sin,pi
import numpy as np
from locality import words, ports, S, err, eye, fmt, write, controlled, K, E, flag


def character(mask,word):
    return (-1)**((mask&word).bit_count())


def label(word):
    return sum((((word>>j)^word)&1)<<(j-1) for j in range(1,5))


def gate(i,j,theta):
    u=eye.copy()
    u[i,i]=u[j,j]=np.cos(theta)
    u[i,j]=-np.sin(theta)
    u[j,i]=np.sin(theta)
    return u


def generate():
    # Characters on four differences. To change a character apply two CZ gates.
    gray=[m^(m>>1) for m in range(16)]
    assert sorted(gray)==list(range(16))
    for a,b in zip(gray,gray[1:]+[gray[0]]):
        assert (a^b).bit_count()==1
    regions={label(w):C for w,C in zip(words,ports)}
    assert len(regions)==10 and all(regions[label(w)]==C for w,C in zip(words,ports))
    for key,C in sorted(regions.items()):
        h,a,b,c=C
        for i,j in [(h,a),(h,b),(a,c)]:
            yield key,i,j,gray


def mixer(word,C,n):
    v=label(word)
    R=eye.copy()
    mx=0
    for key,i,j,gray in generate():
        # In the toggling frame every step changes only the angle of
        # this exchange. Diagonal character switches never change leakage.
        angles=[character(k,v^key) for k in gray]
        total=sum(angles)
        assert total==16*int(v==key)
        peak=max(abs(z) for z in np.cumsum(angles))
        if (i in C)!=(j in C):
            assert peak<=8
            mx=max(mx,sin(peak*pi/(64*n)))
        # Explicitly accumulate one complete Gray cycle on physical labels.
        cell=eye.copy()
        for k,k1 in zip(gray,gray[1:]+[0]):
            cell=gate(i,j,character(k,key)*pi/(64*n))@cell
            digit=(k^k1).bit_length()
            cell[j]*=(-1)**(word&1)
            cell[j]*=(-1)**((word>>digit)&1)
        assert err(cell-gate(i,j,total*pi/(64*n)))<2e-14
        R=np.linalg.matrix_power(cell,n)@R
    assert np.max(abs(R[list(C),0]-.5))<1e-11
    return R,mx


def main():
    rows=[]
    X=flag(.417)
    for n in [1,2,4,8,16,32,64,128]:
        peak=deviation=0
        for word,C in zip(words,ports):
            R,bound=mixer(word,C,n)
            peak=max(peak,bound)
            # Extend the pivot contact to the whole one-upper pointer and restrict back.
            M=controlled(np.diag([1]+[0]*5),X)
            U=K(R,E)@M@K(R.T,E)
            ids=[2*j+b for j in C for b in [0,1]]
            out=U[:,ids]
            ideal=np.eye(12)[:,ids]@controlled(S,X)
            deviation=max(deviation,err(out-ideal))
        assert peak<=sin(pi/(8*n))+1e-14 and deviation<1e-10
        # Bound the restricted action. Contact uses two CZ signs, the
        # two half pulses and a pivot phase, in all at most 3 pi.
        action=60*n*32*pi+15*pi+3*pi
        rows.append([n,60*16*n,60*32*n,fmt(peak),fmt(sin(pi/(8*n))),fmt(deviation),fmt(action)])
    write('pairwise','slices rotations signs max_leakage leakage_ceiling endpoint_error action_ceiling',rows)
    print('Ten lists, twenty words, cyclic character switches and zero endpoint leakage passed.')
    print('Peak amplitude follows the 1/n bound in all eight tests.')


if __name__=='__main__':
    main()
