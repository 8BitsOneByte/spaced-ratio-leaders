"""Exact replay for r<1425. Requires Python only. All locations in peaks.bin are untrusted."""
from pathlib import Path
from struct import iter_unpack
from collections import defaultdict
from hashlib import sha256
from math import comb
from itertools import product
def direct(r,k):
    return sum(comb((r+k+2)//2-i,r-2*i)*comb(k+i,i) for i in range(r//2+1))
def check_sharp():
    def Q(r,k):
        return direct(r+3,k-1)*direct(r-3,k+1),direct(r,k)**2
    def cmp(x,y):return x[0]*y[1]-y[0]*x[1]
    for r,k in [(3,7),(4,16),(5,15),(13,39)]:
        assert min(cmp(Q(r,k),Q(r,k+d)) for d in [-2,2])>0
    q=Q(13,39)
    assert all(cmp(Q(14,k),q)>0 for k in range(14,174,2))
    assert max(cmp(Q(14,k),q) for k in [12,174])<0
    assert cmp(Q(76,514),Q(75,401))>0>cmp(Q(76,516),Q(75,401))
    print('Sharpness checks passed.')
def replay():
    buf=Path('peaks.bin').read_bytes()
    print('peaks',sha256(buf).hexdigest(),flush=True)
    it=iter(iter_unpack('<HH',buf))
    events=defaultdict(list)
    index=0
    for r in range(3,1425):
        for j in range(1,r//3+1):
            n,l=next(it)
            k=(2*n-2-r)//3
            assert 3*k+r==2*n-2 and k>=j+2
            assert l>=j and (r+1+l)%2==0
            for m,t in enumerate([k-2,k,k+2,l,l+158]):
                v=r+(m>=3)
                z=(3*t+v+2)//2
                assert t>=j and z<=10000 and t+j<=(2*z-2)//3
                events[z].append((index,m,t,j))
            index+=1
    assert next(it,None)==None
    print('rays',index,'end length',max(events),flush=True)
    a,b,c=[1],[1],[0]
    pending={}
    done=0
    for n in range(2,max(events)+1):
        width=(2*n-2)//3+2
        if len(a)<width:
            a.append(0)
            b.append(0)
            c.append(0)
        for k in range(len(a)-1,0,-1):
            c[k],a[k],b[k]=a[k],a[k]+b[k-1]+c[k-1],b[k]+c[k-1]
        c[0]=a[0]
        row=[x+y for x,y in zip(c,b)]
        if n<=18:
            assert sum(row)==2**(n-1)
            assert all(row[t]==direct(2*n-2-3*t,t) for t in range(width-1))
        for i,m,t,j in events.pop(n,[]):
            if i not in pending:pending[i]=[None]*5
            h=pending[i]
            assert h[m] is None
            h[m]=(row[t-j]*row[t+j],row[t]**2)
            if all(h):
                x,y=h[1]
                for f in (0,2,3,4):
                    p,q=h[f]
                    assert (x*q-p*y)*(1 if f<3 else -1)>0,(i,m,n,t,j,f)
                del pending[i]
                done+=1
        if n%1000==0:print(n,done,len(pending),flush=True)
    assert not events and not pending and done==index
    print('All four strict comparisons passed on',done,'rays.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    check_sharp()
    replay()
