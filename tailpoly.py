"""Integer tail polynomials adapted from the spaced-ratios supplement."""
from flint import fmpz_poly as P, fmpz
from math import comb
X=P([0,1])

def summands(v,k):
    """v! B(v,k+2X) -- binary splitting for the hypergeometric sum."""
    m=v//2
    p=(v+k+2)//2
    wt=[fmpz(1)]
    for i in range(m):
        wt.append(wt[-1]*(v-2*i)*(v-2*i-1)//(i+1))
    def tree(i,t):
        if i==t:return P([1]),P([1]),P([wt[i]])
        h=(i+t)//2
        a,b,c=tree(i,h)
        d,e,f=tree(h+1,t)
        ax=a*(2*X+(k+h+1))
        ey=e*(X+(p-h))*(X+(p-v+h+1))
        return ax*d,b*ey,c*ey+ax*f
    y=tree(0,m)[2]
    return y if v%2==0 else y*(X+p-m)


def prodlinear(top,bot):
    if top==bot:return X+top
    m=(top+bot)//2
    return prodlinear(top,m+1)*prodlinear(m,bot)
def column(k,n):
    from math import comb
    if k==0:return P([2])
    a=(k+3)//2
    m=k+2-a
    weights=[comb(j,k+2-j) for j in range(a,k+3)]
    def tree(i,t):
        if i==t:return P([1]),P([1]),P([weights[i]])
        h=(i+t)//2
        p,q,r=tree(i,h)
        d,e,f=tree(h+1,t)
        px=p*(X+n-a-h-k)
        ey=e*(X+n-a-h)
        return px*d,q*ey,r*ey+px*f
    s=tree(0,m)[2]
    if k>m:s*=prodlinear(n-a-m,n-a-k+1)
    return s
