"""Numerical diagnostics and plotting for the extreme-count profile."""
from pathlib import Path
import sys
import mpmath as m
m.mp.dps=65
def F(v):
    return m.sqrt((v+m.sqrt(v*v+4))/2)-m.sqrt(max(v-2,0))

def check():
    # Direct integration of both sides of the profile under t=log v.
    C=3+m.pi/2
    p=m.quad(lambda x:F(x)**2,[-2,0,2])
    def g(t):
        v=m.exp(t)
        return v*(F(v)**2+F(-v)**2)
    print('log cutoff, finite part, error')
    for t in [5,10,20,32]:
        val=p+m.quad(g,[m.log(2),t])-2*t
        print(t,m.nstr(val,24),m.nstr(val-C,8))
    assert abs(val-C)<m.mpf('1e-12')
    # Count a fine grid in x without using the inverse formula.
    N=100000
    for v in [-10,-2,0,1,2,3,10]:
        n=sum(k*k*abs(v*N**2-k*k)<=N**4 for k in range(1,4*N+1))
        assert abs(n/N-F(v))<=3/N
        print('grid',v,n,N,m.nstr(F(v),10))
    print('Checks passed.')

def draw(file):
    with Path(file).open('x',encoding='ascii') as f:
        def out(a):print(a,file=f)
        out(r'\begin{tikzpicture}[x=.75cm,y=2.1cm,font=\footnotesize]')
        out(r'\draw[black!45] (0,1.78)--(0,0);')
        for y,s in [(.5,'0.5'),(1,'1'),(1.5,'1.5')]:
            out(r'\draw[black!15] (-8,'+str(y)+')--(10,'+str(y)+');')
            out(r'\node[left] at (-8,'+str(y)+') {$'+s+'$};')
        out(r'\draw (-8,1.78)--(-8,0)--(10,0);')
        for i in range(-8,11,2):
            out(r'\draw ('+str(i)+',0)--++(0,-.03) node[below] {$'+str(i)+'$};')
        out(r'\node[right] at (10,0) {$v$};')
        out(r'\node[right] at (2.32,1.62) {$\sqrt{1+\sqrt2}$};')
        out(r'\draw[densely dashed,black!40] (2,0)--(2,1.553774);')
        out(r'\draw[teal!70!black,line width=.9pt,line join=round] plot coordinates {')
        for i in range(-400,401):
            v=2-10*(i/400)**2 if i<0 else 2+8*(i/400)**2
            out(f'({v:.7f},{float(F(v)):.7f})')
        out(r'};')
        out(r'\fill[teal!70!black] (2,1.553774) circle (1.4pt);')
        out(r'\end{tikzpicture}')
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    check()
    if len(sys.argv)>1:draw(sys.argv[1])
