"""First and second directional derivatives of the saddle approximation to log q."""
from slope import *
T=u*L*L0**2
def data(n=13):
    X=coefficients(n,True)[0]
    def logx(x):
        z=[P()]
        for i in range(1,n+1):
            z.append(x[i]-sum((j*z[j]*x[i-j] for j in range(1,i)),P())/i)
        return z
    R=[a-2*b+c for a,b,c in zip(*map(logx,X))]
    def D(A,r,k):
        g=u*(1-u**2)*L0**2*s*(r*s-k*u*M)
        f,h=divmod(g*T.derivative(),T)
        assert not h
        f+=k*T
        return [P()]+[p.derivative()*g-i*p*f for i,p in enumerate(A)]
    return D(R,1,1),D(D(R,0,1),0,1)

if __name__=='__main__':
    A,B=data()
    ans=[]
    for i in range(449):
        t=Q(i,1000)
        e=E(t)
        a,b=[[float(p(t)/(e**j*1000**(j-m))) for j,p in enumerate(R) if j>=m] for R,m in [(A,2),(B,3)]]
        f=a[0]-sum(map(abs,a[1:]))
        g=-b[0]+sum(map(abs,b[1:]))
        ans.append((f-1.6*max(g,0),i,f,g,f/g if g>0 else 1e6))
    print('best',min(ans),'minf',min(ans,key=lambda z:z[2]),'maxg',max(ans,key=lambda z:z[3]),'smallest ratio',min(ans,key=lambda z:z[4]))
    for z in ans[::40]:print(z)
