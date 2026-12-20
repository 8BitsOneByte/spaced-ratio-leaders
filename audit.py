"""Independent binary automaton checks and sample coefficient replay."""
from math import factorial
from pathlib import Path
from collections import defaultdict
from csv import DictReader
import sys
from hashlib import sha256
import strips, left_strips
from time import monotonic
def formulas():
    rows={}
    for f,kind in [('shift113','R'),('left','L')]:
        data=list(DictReader(Path('runs/'+f+'.csv').open()))
        keys=set()
        for z in data:
            m=z['mode']
            i=int(z['index'])
            N=6*i+3 if kind=='L' else 4*i+(3 if m=='r' else 227)
            assert int(z['positive_coefficients'])==N
            assert len(bytes.fromhex(z['sha256']))==32
            keys.add((m,i))
            rows[kind,m,i]=z
        ideal={('r',i) for i in range(3,1803)}
        if kind=='R':
            ideal|={('k',i) for i in range(1,1803)}
        assert keys==ideal and len(keys)==len(data)
        print(f,len(keys),sum(int(z['positive_coefficients']) for z in data),flush=True)
    return rows
def params(z,x):
    kind,m,i=z
    if kind=='L': r,k=i,1900+i%2+2*x
    elif m=='r': r,k=i,2-i%2+2*x
    else:r,k=1802+i%2+2*x,i
    yield r,k
    yield r+1,k+(-45 if kind=='L' else 113)
    if kind=='L':yield r,k+2
def events(rows):
    d=defaultdict(set)
    for key in rows:
        for x in (0,1,8):
            for r,k in params(key,x):
                n=(r+3*k+2)//2
                assert r==2*n-2-3*k
                d[n].add(k)
    return d
def words(d):
    # Classify the suffixes as ending in 0, in 01, and other words ending in 1.
    a,b,c=[1],[0],[1]
    result={}
    for n in range(2,max(d)+1):
        w=(2*n-2)//3+3
        if len(a)<w:
            a.append(0);b.append(0);c.append(0)
        for i in range(len(a)-1,0,-1):
            a[i],b[i],c[i]=a[i]+b[i-1]+c[i-1],a[i],b[i-1]+c[i]
        a[0],b[0],c[0]=1,1,1
        if n%127==0:assert sum(b)+sum(c)==2**(n-1)
        for k in d.get(n,[]):
            q=[b[j]+c[j] for j in (k-1,k,k+1)]
            assert min(q)>0
            r=2*n-2-3*k
            result[r,k]=q
    return result
def audit():
    start=monotonic()
    rows=formulas()
    W=words(events(rows))
    print('distinct row triples',len(W),round(monotonic()-start,2),flush=True)
    for z,row in rows.items():
        side,mode,i=z
        rep=i in {1,2,3,4,5,11,12,35,104,257,532,901,1313,1774,1802}
        if rep:
            m=left_strips if side=='L' else strips
            p=m.pol(mode,i,1900 if side=='L' else 1802)
            sig=sha256()
            for v in p.coeffs():
                assert v>0
                b=int(v).to_bytes((int(v).bit_length()+7)//8,'big')
                sig.update(len(b).to_bytes(4,'big')+b)
            assert sig.hexdigest()==row['sha256']
        for x in (0,1,8):
            q=[]
            for r,k in params(z,x):
                a,b,c=W[r,k]
                q.append((a*c,b*b))
            (a,b),(d,e)=q[:2]
            if side=='R':
                assert d*b>a*e
            else:
                g,h=q[2]
                assert 24*b*d*g>a*e*g+23*a*d*h
            if not rep:continue
            def scaled(r,k):
                a,b,c=W[r,k]
                j=r if mode=='r' else k
                y=3 if mode=='r' else 1
                return a*c*factorial(j-y)*factorial(j+y),b*b*factorial(j)**2
            Q=[scaled(r,k) for r,k in params(z,x)]
            (a,b),(d,e)=Q[:2]
            if side=='L':
                g,h=Q[2]
                v=(i+1)**2*(24*b*g-23*a*h)*d-(i+4)*(i-2)*a*e*g
            elif mode=='r':
                v=(i+1)**2*d*b-(i+4)*(i-2)*a*e
            else:
                v=(i+1)*(i+113)*d*b-i*(i+114)*a*e
            assert v==int(p(x)),(z,x)
        if rep:print(*z,'replayed',round(monotonic()-start,2),flush=True)
    print('All rows passed at 0, 1, 8. All requested full polynomial replays passed.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    audit()
