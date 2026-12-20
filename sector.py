"""Rational bounds in the sector used for the left endpoint."""
from left_derivatives import *
def certify():
    if not __debug__:raise RuntimeError
    A,B=data()
    assert A[:2]==[0,0] and B[:3]==[0,0,0]
    D=L0*L*Z
    P0=s*M*((L+u*L.derivative())*Z-2*u*L*Z.derivative())
    # -1 < r log(N)_r < 2. Also eta/m < 9, on the full domain.
    for p in [D+P0,2*D-P0,9*M*Z**2-L]:
        for i in range(448):
            assert bound(p,Q(i,1000),Q(i+1,1000))[0]>0
    def lower(arr,j,lo,hi):
        a,b=bound(E,lo,hi)
        if a<=0:return -1
        z=bound(arr[j],lo,hi)[0]
        return z/(b if z>=0 else a)**j-sum(norm(arr[t],lo,hi)/(a**t*1000**(t-j)) for t in range(j+1,len(arr)))
    todo=[(Q(0),Q(3,10),0)]
    rows=[]
    while todo:
        lo,hi,level=todo.pop()
        a=lower(A,2,lo,hi)
        b=lower(B,3,lo,hi)
        if a>Q(7,5) and b>Q(-57,100):
            rows.append((float(a),float(b),level))
            continue
        assert level<22,(lo,hi,a,b)
        mid=(lo+hi)/2
        todo.extend([(lo,mid,level+1),(mid,hi,level+1)])
    print('sector intervals',len(rows),'bounds',min(x[0] for x in rows),min(x[1] for x in rows),'depth',max(x[2] for x in rows))
    assert Q(7,5)*Q(9,10)**2-Q(1104,1000)*Q(57,100)*Q(11,10)**3-Q(48,10**6)*Q(11,10)**2>Q(1,4)
    print('Left comparison passed.')
if __name__=='__main__':certify()
