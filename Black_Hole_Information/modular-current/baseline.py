"""Re-run the first-doubling estimates used by the interval certificate."""
from fractions import Fraction as F
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'coherent-loading'))
from pulse import phase, estimates, bounds, coupling, root_hi
from strong import census

if not __debug__:
    raise SystemExit('Enable assertions.')


def main():
    assert phase()>F('.9613')
    estimates()  # Includes the three rounded upper bounds below.
    l,h=coupling(F(2))
    assert l*F('.9613')/root_hi(F(2))>F('.000169')
    assert h*root_hi(F(1,2))<F('.000176')
    lo,hi=bounds(F(6),F('.056'),F('.0023'),F('.000016'),F('.000169'),F('.000176'))
    assert 36*hi<F('.000002663')<F(1,81)
    print('Real phase moment > .9613, x(6) < .000002663')
    prob,excess,deficit=census(84)
    assert prob<F('.1491') and excess<F('.01801') and deficit<F('.00263')
    print('Height 84 union, excess, deficit upper bounds .1491, .01801, .00263 passed.')


if __name__=='__main__':
    main()
