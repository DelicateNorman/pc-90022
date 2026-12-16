"""Independent Pauli-string real matrices; numerical diagnostics at golden phases."""
from itertools import product
import numpy as np
from scipy.linalg import qr, solve_triangular
from functools import lru_cache


def odd(w):
    return w.count(2)%2


def comm(w,u):
    v=tuple(a^b for a,b in zip(w,u))
    s=1j
    for a,b in zip(w,u):
        if a*b and a!=b:
            s*=1j if (b-a)%3==1 else -1j
    return v,2*s.real


@lru_cache(None)
def basis(n):
    old=[w+(0,) for w in product(range(4),repeat=n) if odd(w)]
    rows={w:i for i,w in enumerate(w for w in product(range(4),repeat=n+1) if not odd(w))}
    return old,rows


def operators(h,b):
    n=len(h)
    old,R=basis(n)
    A=np.zeros((len(R),len(old)))
    K=A.copy()
    for j,w in enumerate(old):
        for i in range(n):
            v,c=comm((0,)*i+(3,)+(0,)*(n-i),w)
            if c:
                A[R[v],j]+=h[i]*c/2
                if i<b:K[R[v],j]+=h[i]*c/2
            for a in (1,2,3):
                v,c=comm((0,)*i+(a,a)+(0,)*(n-i-1),w)
                if c:A[R[v],j]+=c/4
    return A,K


def test(h,b,ratio,r):
    n=len(h)
    A,K=operators(h,b)
    K*=ratio
    Q,R=qr(A,mode='economic')
    B=A+K
    S,T=qr(B,mode='economic')
    Z=np.zeros(A.shape[0])
    Z[basis(n)[1][(0,)*(r-1)+(3,)+(0,)*(n+1-r)]]=1
    p=Z-Q@(Q.T@Z)
    p1=Z-S@(S.T@Z)
    assert np.linalg.norm(A.T@p)<1e-11
    assert np.linalg.norm(B.T@p1)<1e-11
    def step(v):
        return p-Q@solve_triangular(R.T,K.T@v,lower=True)
    y=p
    total=np.zeros_like(p)
    cost=0
    for m in range(1,8):
        cost+=np.sum((y-p)**2)
        total+=y
        residual=np.linalg.norm(B.T@total-K.T@y)
        assert residual<1e-10*max(1,np.linalg.norm(y))
        assert np.linalg.norm(total/m-p)**2<=cost/m+1e-10
        assert abs(y@p-p@p)<1e-10
        y=step(y)
    defect=np.linalg.norm(S.T@total/m)
    # Also check the transfer identity for the first update separately.
    assert np.allclose(S.T@step(p),solve_triangular(T.T,K.T@step(p)-K.T@p,lower=True))
    lower=Z @ p-np.linalg.norm(total/m-p)-defect
    assert p1@p1+1e-10>=max(0,lower)**2/max(p@p,1e-12)
    return np.array([p@p,p1@p1,cost/m])


if __name__=="__main__":
    if not __debug__:raise ValueError("enable assertions")
    from currents import local,cut,Q
    for b in (1,2):
        h=[Q(3,4),-Q(1,3),Q(5,8),Q(7,5)]
        shift=[-v/2 if i<b else 0 for i,v in enumerate(h)]
        a=np.array(cut(*local(h,shift,3),3),float)
        assert np.allclose(test(np.array(h[:-1],float),b,-.5,3),a,atol=1e-12,rtol=0)
    print("two neutral-sector vs full-space checks")
    checks=0
    for b,w in product((1,2),(.5,.625,2.,5.)):
        sample=[]
        for phi in [0,.7,1.9,4.6]:
            h=w*np.cos((np.sqrt(5)-1)*np.pi*np.arange(1-b,6-b)+phi)
            old=new=1
            for n in (3,4,5):
                a,c,d=test(h[:n],b,(.5-w)/w,b+1)
                assert 0<=a<=old+1e-11 and 0<=c<=new+1e-11
                if w==.5:assert a==c and d==0
                old,new=a,c
                checks+=1
            sample.append(d)
        print("b W and n=5 M=7 cost^2 range",b,w,min(sample),max(sample),flush=True)
    print("golden tests",checks)
