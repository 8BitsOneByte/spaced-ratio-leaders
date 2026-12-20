"""Strict one-step logarithmic comparison, after a harmonic-mean bound."""
from tailpoly import column,summands
from pathlib import Path
from time import perf_counter
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import csv,sys

def pol(mode,i,threshold):
    k=threshold+(i-threshold)%2
    def A(r,k):
        a,b,c=[summands(r-3*j,k+j) for j in [-1,0,1]]
        return a*c,b*b
    a,b=A(i,k)
    d,e=A(i+1,k-45)
    g,h=A(i,k+2)
    return (24*b*g-23*a*h)*d*(i+1)**2-a*e*g*(i+4)*(i-2)

def verify(params):
    mode,i,threshold=params
    t=perf_counter()
    p=pol(mode,i,threshold)
    v=p.coeffs()
    if len(v)!=6*i+3 or min(v)<=0:
        raise ArithmeticError((mode,i,len(v),[j for j,f in enumerate(v) if f<=0][:10]))
    digest=sha256()
    for m in v:
        b=int(m).to_bytes((int(m).bit_length()+7)//8,'big')
        digest.update(len(b).to_bytes(4,'big')+b)
    return mode,i,len(v),digest.hexdigest(),round(perf_counter()-t,3)

def run(lo,hi,threshold,workers,path):
    start=perf_counter()
    todo=[(mode,i,threshold) for i in range(lo,hi+1) for mode in ('r',) if i>=3]
    with Path(path).open('x',newline='',encoding='ascii') as f,ProcessPoolExecutor(workers) as ex:
        w=csv.writer(f)
        w.writerow(['mode','index','positive_coefficients','sha256','secs'])
        for t,v in enumerate(ex.map(verify,todo)):
            w.writerow(v)
            if (t+1)%50==0 or t+1==len(todo):
                f.flush()
                print(t+1,v[1],round(perf_counter()-start,1),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:5]),sys.argv[5])
