"""A second check using the run count and symbolic differentiation."""
from fractions import Fraction
from math import comb
from functools import lru_cache
import sympy as sp

@lru_cache(None)
def from_runs(n,k):
    return sum(comb(i,k+2-i)*comb(n-i,k) for i in range((k+3)//2,min(k+2,n-k)+1))

def Q(r,k,j):
    n=(r+3*k+2)//2
    return Fraction(from_runs(n,k-j)*from_runs(n,k+j),from_runs(n,k)**2)

def ray(r,j):
    first=j+(r-j)%2
    old=Q(r,first,j)
    left=0
    k=first
    while True:
        new=Q(r,k+2,j)
        if new<=old:
            assert Q(r,k+4,j)<new
            return old,max(left,new),k
        left,old=old,new
        k+=2

def symbolic():
    u=sp.Symbol('u')
    M=1-5*u**2+8*u
    D=1-5*u**2
    J=25*u**3-25*u**2+15*u+1
    V=u*(1-u**2)*(D**2+16*u)/D**2
    m=u*M/D
    x=sp.cancel(m/(3+m))
    Y=(1+u)/(1-u)
    rho2=4*u**2/(1-u**2)
    W=Y**3/(3*Y-Y**2-1)**2
    g2=Y**3*(1-u**2)/(1-rho2)**2
    d=lambda a:sp.cancel(sp.diff(a,u)/sp.diff(x,u))
    fp=d(sp.log(W)/2)
    g1=sp.cancel(-6*x*(fp+d(sp.log(g2*m/V)/2)))
    target=-32*u**2*(5*u-3)*(125*u**5-375*u**4+200*u**3-10*u**2-45*u-7)/(D*J**2)
    assert sp.cancel(g1-target)==0
    p=sp.Poly([1875,-13000,21500,-12600,1050,840,-116,-72,11],u)
    assert p.is_irreducible and sp.rem(sp.fraction(d(fp))[0],p.as_expr(),u)==0
    assert p.count_roots(sp.Rational(1,8),sp.Rational(1,4))==1
    T=125*u**6+150*u**5-775*u**4+820*u**3-345*u**2+86*u+3
    assert sp.cancel(sp.diff(d(sp.log(rho2)/2),u)-(u+1)*(5*u-3)*T/(3*u**2*(u-1)**2*J**2))==0
    assert 345**2<4*86*(820-sp.Rational(3,10)*775)
    print('Symbolic identities and root isolation passed.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    symbolic()
    cases=0
    diffs=[]
    for a in range(1,41):
        for j in range(1,a+1):
            z=[ray(3*a+r,j) for r in range(3)]
            assert z[2][0]>z[1][0]>z[0][0]
            cases+=1
            if not z[2][1]>z[1][0]:diffs.append((a,j))
    print('Global runner-up controls:',cases,'exceptions:',len(diffs),diffs[:20])
