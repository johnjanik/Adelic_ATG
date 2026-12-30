"""Resource bounds for binary launch discrimination and a scale change."""
from rates import F, M, ln, show, root_up, write
import csv


def lower_trials(sq,target):
    # For n independent starts the global pure-state trace distance is bounded
    # by sqrt(1 - (1-sq)^n). The adjacent integers are separated with rational
    # enclosures of the logarithms.
    a=ln(1/(1-target*target),0),ln(1/(1-target*target),1)
    b=ln(1/(1-sq),0),ln(1/(1-sq),1)
    n=1+a[0]//b[1]
    assert (n-1)*b[1]<a[0]<=a[1]<n*b[0]
    return n


def main():
    with open('rates.txt') as f:
        hi=F(next(line.split()[-1] for line in f if line.startswith('Full variance')))
    delay=2
    sq=delay**2*hi
    print('Best equal-prior success upper',show((0*hi,(1+root_up(sq))/2),13)[1])
    rows=[]
    for goal in map(F,['.51','.6','.75','.90','.95','.99','.999']):
        n=lower_trials(sq,2*goal-1)
        rows.append([float(goal),n])
        print('At least',n,'independent trials for',str(float(goal)))
    write('trials','target_success count_lower',rows)
    points=[]
    for j in range(61):
        length=F(1,2**j)
        gap=(1+F(2,3)*M*delay)*root_up(2*delay*length*hi/(1-M))
        gap=min(root_up(sq),gap)
        points.append([j,str(length),show((F(0),gap),18)[1]])
    write('shrinking','power length contrast_upper',points)
    print('Width 2^(-20) contrast below',points[20][-1])
    # For the binary entropy bound on an event with arrival >= 1/2.
    # Pinsker alone forbids false-alarm probability <= .49 at unit strength.
    with open('costs.csv') as f:
        for row in csv.DictReader(f):
            if row['coupling']=='1':
                cap=F(row['entropy_upper'])
                assert 2*F('.01')**2>cap


if __name__=='__main__':
    main()
