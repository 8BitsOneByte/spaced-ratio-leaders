"""Generate the profiles in the critical window. The plot is illustrative."""
from math import sqrt,fsum
from constants import constants

gamma=float(constants()[3].mid())
def H(y,u,N=180):
    a=gamma*y
    def term(v):
        b=2*a
        if v<=b-.5:return 0.
        hi=(v+sqrt(v*v+4*a))/2
        t=sqrt(hi)-sqrt(b)
        if v>=2*sqrt(a):
            r=sqrt(max(v*v-4*a,0))
            w=max(b,(v-r)/2)
            t-=max(0,sqrt(min(hi,(v+r)/2))-sqrt(w))
        return t
    x=N+u
    return sqrt(2*y)+(fsum(term(n+u) for n in range(-1,N))+a*(2/sqrt(x)+.5/x**1.5+.125/x**2.5))/sqrt(gamma)

def series(y):
    a=gamma*y
    X=set(i/600 for i in range(601))
    for z in [(2*a+.5)%1,(2*sqrt(a))%1]:
        for j in (-1,1):
            X.add(z)
            X.update(z+j*10**-k for k in range(3,8) if 0<=z+j*10**-k<=1)
    return [(x,H(y,x)/(2*sqrt(2*y))) for x in sorted(X)]
if __name__=='__main__':
    for y in [.01,.25]:
        v=series(y)
        print(y,min(v,key=lambda t:t[1]),max(v,key=lambda t:t[1]),H(y,0)-H(y,1))
        for u,w in v[::40]:assert abs(H(y,u)-H(y,u,520))<5e-8
