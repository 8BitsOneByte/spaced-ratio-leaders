"""Directional derivative in the unshifted local coordinate, all polynomials exact."""
from shift_series import *
def bound(p,a,b):
    t=p(u+a)
    r=P([abs(x) for x in t.coeffs()])(b-a)-abs(t[0])
    return t[0]-r,t[0]+r
def norm(p,a,b):return max(map(abs,bound(p,a,b)))
def series(c,n):
    x=coefficients(n,True)[0]
    A=conv(x[0],x[2],n)
    B=conv(x[1],x[1],n)
    assert A[0]==B[0]==one
    q=[one]
    for i in range(1,n+1):q.append(A[i]-sum((B[j]*q[i-j] for j in range(1,i+1)),P()))
    T=u*L*L0**2
    g=u*(1-u**2)*L0**2*s*(s-c*u*M)
    f,r=divmod(g*T.derivative(),T)
    assert not r
    f+=c*T
    D=[p.derivative()*g-i*p*f for i,p in enumerate(q)]
    return x,D
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    X,D=series(113,13)
    print('main factor',D[1].factor(),flush=True)
    V=[]
    for i in range(449):
        t=Q(i,1000)
        g=E(t)
        a=[float(d(t)/(g**(j+1)*1000**(j-1))) for j,d in enumerate(D) if j]
        V.append((a[0],a[0]-sum(map(abs,a[1:])),sum(a),i,a[:4]))
    print('minimum',min(V),min(V,key=lambda x:x[1]),min(V,key=lambda x:x[2]))
