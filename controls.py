"""Cut, time-sign, and averaging controls in the Pauli basis."""
import numpy as np
from pauli import operators,basis


def negative():
    n=4
    b=2
    phi=.71
    alpha=(np.sqrt(5)-1)/2
    w=2
    theta=2*np.pi*alpha
    h=np.cos(theta*np.arange(1-b,1-b+n)+phi)
    f=np.cos(theta*np.arange(1,n+1)+(phi-b*theta))
    assert np.max(abs(h-f))<2e-15
    A,K=operators(w*f,b)
    B=A+(.5/w-1)*K
    seeded=w*h.copy()
    seeded[:b]=.5*h[:b]
    direct=operators(seeded,b)[0]
    assert np.max(abs(B-direct))<3e-15
    assert np.max(abs(2*A-B-direct))>1
    shifted=np.roll(seeded,1)
    shift_error=np.max(abs(operators(shifted,b)[0]-B))
    assert abs(shift_error-np.max(abs(shifted-seeded)))<3e-15
    assert shift_error>0.9
    cols,rows=basis(n)
    leak=A[[rows[v] for v in rows if v[-1]!=0]]
    diag=np.diag([.5 if w[-2]!=0 else 0. for w in cols])
    assert np.array_equal(leak.T@leak,diag)
    source=np.zeros(len(rows))
    source[rows[(0,0,3,0,0)]]=1
    W=A @ np.linalg.inv(A.T@A)
    p=source-W@(A.T@source)
    V=B-A
    q=p-W@(V.T@p)
    correct=B.T@(p+q)-V.T@q
    assert np.linalg.norm(correct)<1e-12
    assert np.linalg.norm(B.T@(p+q)-V.T@p)>1e-6
    assert np.linalg.norm(B.T@(p+q)+V.T@q)>1e-6
    print('leakage Gram',len(cols),'columns; four incorrect variants rejected')


if __name__=='__main__':
    if not __debug__:raise ValueError("enable assertions")
    negative()
