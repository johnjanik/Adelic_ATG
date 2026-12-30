"""Stationary mixed states can hide a change of the individual exchanges."""
from core import *
from record import weights


def compare(r,x,mode):
    f=codes(r)
    p=weights(r,x)
    label={'weight':int.bit_count,'single':lambda s:s & ~1,
           'diagonal':lambda s:s}[mode]
    # In the inputs before W, s is constant and pi_s selects the word blocks.
    # Relabel each block back to the original X basis for the repeat test.
    signs=np.array([[(-1)**(s>>j&1) for s in space(r)] for j in range(r)])
    C=one=bare=cost=0.
    matrices={}
    outputs=[]
    for s in space(r):
        pi=tuple(label(s^a) for a in f)
        if pi not in matrices:
            matrices[pi]=turn(x,pi)
        V=matrices[pi]
        outputs.append(V)
        z=s^np.repeat(f,4)
        X=signs[:,z]
        transition=abs(V)**2
        repeat=np.sum((X@transition)*X)/(n*r)
        C+=p[s]*repeat
        one+=repeat/(1<<r)
        # Prepare I/n with just the chosen spare pair pulsed, the others tracial.
        bare+=np.sum((X@transition)*(1+x*X))/(n*r*(1<<r))
        # For the unmodified unwritten input compute its entropy cost.
        cost+=np.sum(transition*(np.log(p[z])[None,:]-np.log(p[z])[:,None])
                     *p[z][None,:])/n
        if mode=='weight':
            assert np.max(abs(V*(p[z][:,None]-p[z][None,:])))<1.e-13
    variation=max(np.linalg.norm(V-outputs[0]) for V in outputs)
    assert abs(bare-x*one)<2.e-13
    alsoclean=mode!='weight'
    assert (variation<1.e-10)==alsoclean
    if alsoclean:
        assert abs(C-one)<2.e-13
        assert abs(cost-r*np.arctanh(x)*x*(1-C))<2.e-13
    assert (abs(cost)<1.e-10)==(mode!='single')
    assert (abs(1-C)<1.e-10)==(mode=='diagonal')
    assert (abs(1-one)<1.e-10)==(mode=='diagonal')
    return [r,x,mode,*[f'{y:.11g}' for y in (C,one,bare,cost,variation)]]


if __name__=='__main__':
    rows=[compare(r,x,m) for r in (4,5) for x in (.05,.2,.6)
          for m in ('diagonal','single','weight')]
    write('separate','bits x algebra repeat tracial_repeat one_pair_mean cost variation',rows)
    print('Eighteen tests of the repeated reading and single-pair pulse.')
    print('Hamming weight preserves both calibration states but fails repetition and reversal.')
