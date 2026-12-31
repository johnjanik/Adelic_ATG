"""Generate independent histograms for the finite-delay experiment."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from sys import argv, path
from subprocess import run

path.insert(0,str(Path(__file__).resolve().parents[1]/'phase-memory'))
from energy import V,Z

DRAWS=25000000
BLOCKS=4
OFFSET=7362101


def generate(directory,count,offset):
    directory.mkdir(exist_ok=True,parents=True)
    run(['g++','-O3','-std=c++17','-Wall','-Wextra','pairs.cpp','-o',directory/'pairs'],check=True)
    def sample(k):
        with (directory/f'batch{k}').open('w') as stream:
            run([directory/'pairs',str(count),str(offset+k),str(float((V[0]/Z[0])**2))],
                stdout=stream,check=True)
        return k
    with ThreadPoolExecutor(4) as pool:
        for k in pool.map(sample,range(BLOCKS)):
            print('Completed batch',k,flush=True)


if __name__=='__main__':
    generate(Path(argv[1]).resolve(),DRAWS,OFFSET)
