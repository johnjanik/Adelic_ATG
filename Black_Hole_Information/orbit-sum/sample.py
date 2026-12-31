"""Produce independent full-orbit histograms for the integration."""
import subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from sys import argv

# Rows are ascending source anchors. (1,1) samples the original state.
PLAN={(6,5):48,(7,6):48,(7,5):24,(2,1):12,(3,2):8,(4,3):6,
      (5,4):5,(5,3):3,(1,1):48}
BLOCKS=4


def label(z):
    return str(z[0])+str(z[1])


def simulate(job):
    directory,z,k=job
    n=PLAN[z]*1000000//BLOCKS
    seed=64103900+1000*z[0]+10*z[1]+k
    with (directory/f'row{label(z)}-{k}').open('w') as f:
        subprocess.run([directory/'orbit',*map(str,(*z,n,seed))],stdout=f,check=True)
    return z,k


if __name__=='__main__':
    d=Path(argv[1]).resolve()
    d.mkdir(parents=True,exist_ok=True)
    subprocess.run(['g++','-O3','-std=c++17','-Wall','-Wextra','orbit.cpp',
                    '-o',d/'orbit'],check=True)
    with ThreadPoolExecutor(4) as pool:
        for a,b in pool.map(simulate,[(d,z,k) for z in PLAN for k in range(BLOCKS)]):
            print('Completed',label(a),b,flush=True)
