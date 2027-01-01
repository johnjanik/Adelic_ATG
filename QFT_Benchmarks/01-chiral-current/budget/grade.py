"""Score only after running readout.py. Percentages are used in tables."""
import csv
import numpy as np

from readout import reconstruct
from experiment import (BITS, CUTS, GAIN, K, P, POL, REPEATS, SHOTS, calibration,
                        decode, invert, program, run, relative_entropy, curvature, rounded)
from holdout import density, spectrum
import receiver

TRUE = density(CUTS[1:-1])
DX = (CUTS[2:] - CUTS[:-2])/2
F = spectrum(K)
RI = np.random.default_rng(104925)


def table(name,fields,rows):
    with open(name+'.csv','w',newline='') as out:
        writer=csv.writer(out,lineterminator='\n')
        writer.writerow(fields.split())
        for row in rows:
            writer.writerow([f"{x:.11g}" if isinstance(x,(float,np.floating)) else x for x in row])


def score(pred):
    e = (np.abs(pred-TRUE)@DX)/(TRUE@DX)*100
    return np.where(np.isfinite(e),e,np.inf)


def references():
    # Reuse the original ideal code on each holdout. The reference does not enter readout.
    ideal = []
    for i in range(len(TRUE)):
        cuts,_,e=receiver.predict(lambda k:spectrum(k)[i])
        np.testing.assert_array_equal(cuts,CUTS)
        ideal.append(e)
    np.savez_compressed("ideal.npz",density=np.array(ideal))
    return np.array(ideal)


def main():
    cal = calibration()
    with np.load('counts.npz') as f:
        counts = f['counts']
    with np.load('predictions.npz') as f:
        np.testing.assert_array_equal(f['cuts'],CUTS[1:-1])
        pred = f['density']
    ideal = score(references())
    known = program(F)[1]
    noiseless = score(np.array([decode(x,cal) for x in known]))
    test = score(pred)
    table("runs","source repetition percent ideal_percent added_pp negatives",
          [(j+1,i+1,test[i,j],ideal[j],test[i,j]-ideal[j],int(np.sum(pred[i,j]<0)))
           for j in range(20) for i in range(REPEATS)])
    table("sources","source ideal_pct infinite_shots_pct median_pct worst_pct pass_count",
          [(j+1,ideal[j],noiseless[j],np.median(test[:,j]),test[:,j].max(),sum(test[:,j]<5))
           for j in range(20)])
    print("Percentages are weighted absolute errors on the 399 interior cuts.")
    passed = (test<5)
    print(f"Primary {passed.sum()}/{test.size} under 5%, smallest per-source pass count {passed.sum(axis=0).min()}/16")
    print(f"At most 0.382624%: {(test<=.382624).sum()}/{test.size}")
    print(f"At most 0.1 percentage point added: {(test-ideal<=.1).sum()}/{test.size}")
    print(f"Paired median increase {np.median(test-ideal):.6f} pp")
    print("Saturations",int(np.sum(np.linalg.norm(2*counts.astype(float)/SHOTS-1,axis=-1)>.99*POL)))
    print("Minimum supply margins",np.load('supply.npz')['slack'].min(axis=(0,1)))
    print("Maximum applied angle",f"{np.max(abs(GAIN*F/np.sqrt(POL))):.8g}")
    rows=[]
    def add(case,val,e):
        row=[case,val,e.size,*np.quantile(e,[.5,.95,1]),int((e<5).sum()),
             int((e<=.382624).sum()),int((e-ideal<=.1).sum())]
        rows.append(row)
        print(f"{case:<18} {val:<8}  median {row[3]:.6f}%   max {row[5]:.6f}%   pass {row[6]}/{row[2]}",flush=True)
    add("ideal","full",ideal)
    add("infinite_shots",BITS,noiseless)
    for b in [10,12,14,16,18,20,22]:
        if b==18:
            add("shot_power",b,test)
        else:
            cnt,_ = run(F,shots=2**b,seed=731042+b)
            add("shot_power",b,score(reconstruct(cnt,2**b,cal)))
    for b in (6,8,10,12,16):
        cnt,_ = run(F,bits=b,seed=831042+b)
        add("source_bits",b,score(reconstruct(cnt,SHOTS,cal)))
    for b in (12,16,20,24):
        add("moment_bits",b,score(reconstruct(counts,SHOTS,cal,mean_bits=b)))
    add("discard_imag",1,score(reconstruct(counts,SHOTS,cal,discard_phase=True)))
    # Diagnostic. Perturb each synthesized first moment independently by a signed
    # step of 2^-20 after quantization. No changes to the rotation or counts.
    c,analysis,trans = cal
    perturbed=np.empty_like(pred)
    for i,j in np.ndindex(test.shape):
        alpha = invert(2*counts[i,j].astype(float)/SHOTS-1)
        m=rounded((analysis@(alpha.conj()[:,None]*trans)).imag,30)
        m += RI.choice([-1.,1.],size=m.shape)*2**-20
        perturbed[i,j]=curvature(CUTS,relative_entropy(c,m,P.noise))
    add("extra_cut_noise","2^-20",score(perturbed))
    table("sweep","case setting runs median_pct p95_pct worst_pct under5 at_previous added_le_0.1pp",rows)
    print("PASS" if passed.mean() >= .95 and passed.sum(axis=0).min()>=14 else "FAIL")


if __name__=="__main__":
    main()
