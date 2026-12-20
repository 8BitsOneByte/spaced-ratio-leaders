"""Exact polynomial and interval controls for the constants in the transition law."""
from flint import fmpq,fmpq_poly,arb,ctx,nmod_poly
ctx.prec=220
coeff=[11,-72,-116,840,1050,-12600,21500,-13000,1875]
P=fmpq_poly(coeff)
X=fmpq_poly([0,1])
def evaluate(q,x):
    v=arb(0)
    for c in q.coeffs()[::-1]:v=v*x+arb(c)
    return v
def derivative(t):
    a,b=t
    g=a.derivative()*b-a*b.derivative()
    h=b*b
    r=g.gcd(h)
    return g//r,h//r
s=1-5*X**2
M=s+8*X
A=X*M
B=A+3*s
dA,dB=derivative((A,B))
def dw(pair):
    a,b=derivative(pair)
    a*=dB;b*=dA
    c=a.gcd(b)
    return a//c,b//c
J=25*X**3-25*X**2+15*X+1
p1=M*dB,s*(1-X**2)*dA
g1=-32*X**2*(5*X-3)*(125*X**5-375*X**4+200*X**3-10*X**2-45*X-7),s*J**2

def constants():
    # Degree 8 irreducible over F_31. Prime divisors of 8 reduce to 2.
    a=nmod_poly(coeff,31)
    u=nmod_poly([0,1],31)
    z=u
    for i in range(1,9):
        z=(z**31)%a
        if i==4:assert (z-u).gcd(a).degree()==0
    assert z==u
    lo,hi=fmpq(1,8),fmpq(1,4)
    assert P(lo)>0>P(hi)
    for i in range(200):
        m=(lo+hi)/2
        if P(m)>0:lo=m
        else:hi=m
    x=arb(lo).union(arb(hi))
    def F(t):
        a,b=t
        return evaluate(a,x)/evaluate(b,x)
    w=F((A,B))
    assert arb('.10938')<w<arb('.10939') and F(dw(p1)).contains(0)
    h=F(dw(dw(p1)))
    j=F(dw(dw(dw(p1))))
    alpha=(1/w-4)/6
    beta=F(dw(dw(g1)))/(12*w*h)
    gamma=-j/(8*h)
    c=108*w**4*h
    assert h>0 and gamma>0 and c>0
    return w,alpha,beta,gamma,c
if __name__=='__main__':
    for name,v in zip(('saddle','alpha','beta0','gamma','scale'),constants()):
        print(name,v.str(38))
