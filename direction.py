"""Rational interval subdivision for the optimal shift."""
from slope import *
def proof():
    if not __debug__:raise RuntimeError
    X,D=series(113,18)
    assert D[0]==0
    todo=[(Q(0),Q(56,125),0)]
    passed=[]
    while todo:
        lo,hi,k=todo.pop()
        a,b=bound(E,lo,hi)
        if a>0:
            main=bound(D[1],lo,hi)[0]/b**2
            if main>Q(1,20):
                loss=sum(norm(D[j],lo,hi)/(a**(j+1)*1000**(j-1)) for j in range(2,14))
                if main-loss>Q(1,20):
                    size=max(sum(norm(p,lo,hi)/(50*a)**i for i,p in enumerate(row)) for row in X)
                    if size<2:
                        passed.append((float(main-loss),float(size),k))
                        continue
        assert k<25,(lo,hi,k)
        mid=(lo+hi)/2
        todo.extend([(lo,mid,k+1),(mid,hi,k+1)])
    print('intervals',len(passed),'minimum margin',min(x[0] for x in passed),'max norm',max(x[1] for x in passed),'depth',max(x[2] for x in passed))
    assert Q(9*100**14,1000**12)+Q(20*200000*10**33,1000**17)<Q(1,10**6)
    print('Directional derivative and errors passed.')
if __name__=='__main__':proof()
