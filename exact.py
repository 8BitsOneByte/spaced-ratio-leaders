"""Exact comparison of the two leading values, with an independent binary-word control."""
from constants import constants,ctx,arb
from math import comb
from fractions import Fraction
from itertools import product
from collections import Counter
from functools import lru_cache
import sys
@lru_cache(5000)
def count(q,k):
    assert q>=0 and k>=0 and (q+k)%2==0
    s=(q+k+2)//2
    a=max(0,q-s)
    z=comb(s-a,q-2*a)*comb(k+a,a)
    total=z
    for i in range(a,q//2):
        z,r=divmod(z*(q-2*i)*(q-2*i-1)*(k+i+1),(s-i)*(s-q+i+1)*(i+1))
        assert r==0
        total+=z
    return total
def controls():
    for n in range(2,15):
        H=Counter()
        for a in product('01',repeat=n-1):
            x=''.join(a)+'1'
            H[x.count('10')+x.count('011')]+=1
        assert set(H)==set(range((2*n-2)//3+1))
        for k,w in H.items():assert count(2*n-2-3*k,k)==w
    assert count(5,1)!=count(2,2)
    print('Binary controls passed at lengths 2 through 14.')
def ratio(r,j,k):
    return Fraction(count(r+3*j,k-j)*count(r-3*j,k+j),count(r,k)**2)
def leaders(r,j,last=None):
    lo=j+(r-j)%2
    Q=lambda k:ratio(r,j,k)
    if last is None:
        a,b=0,2*r
        assert Q(lo+2*b)>Q(lo+2*b+2)
        while a<b:
            m=(a+b)//2
            if Q(lo+2*m)<Q(lo+2*m+2):a=m+1
            else:b=m
        k=lo+2*a
    else:
        k=last
        assert k>=lo and Q(k)>=Q(k+2)
        while k>=lo+2 and Q(k-2)>=Q(k):k-=2
    top=Q(k)
    other=max(Q(k-2) if k>=lo+2 else 0,Q(k+2))
    assert top>=other>0
    f=top/other
    # Enclose log exactly via log1p of the exact rational excess.
    gap=(arb(f.numerator-f.denominator)/f.denominator).log1p()
    return k,gap,f==1
def check(r,params):
    _,alpha,beta,gamma,C=params
    k=None
    answers=[0]*3
    ties=0
    for j in range(1,r//3+1):
        k,g,tie=leaders(r,j,k)
        ties+=tie
        for i,p in enumerate([1,2,3]):
            # y=1/4, sigma=p/4.
            lhs=4*g*r**3
            rhs=C*arb(r).sqrt()**p
            assert lhs<rhs or lhs>rhs
            answers[i]+=int(lhs<rhs)
        if j==1:
            u=alpha*r+beta
            v=u-(u+arb(1)/2).floor()
            signed=g*r**3/C-abs(v)
            assert -1<signed<1
    print('r',r,'gaps',r//3,'exact ties',ties,'counts',answers,'j=1 error',signed.str(6),flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    controls()
    a=constants()
    for r in map(int,sys.argv[1:]):check(r,a)
