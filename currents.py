"""Exact matrix checks for the local-current formulation; not evidence of localization."""
from itertools import combinations
from sympy import Matrix,SparseMatrix,eye,zeros,Rational as Q,kronecker_product as kron


def hamiltonian(fields):
    n = len(fields)
    H = zeros(2**n)
    for i in range(2**n):
        z = [1-2*int(c) for c in format(i,'0%db'%n)]
        H[i,i] = sum(v*Q(f)/2 for v,f in zip(z,fields))+sum(Q(v*w,4) for v,w in zip(z,z[1:]))
        for t in range(n-1):
            if z[t]!=z[t+1]:
                H[i,i^(3 << (n-2-t))]=Q(1,2)
    return H


def local(fields,shift,n):
    H=hamiltonian(fields[:n+1])
    V=hamiltonian([(x+y) for x,y in zip(fields[:n+1],shift[:n+1])])-H
    old=[];pert=[]
    for i,j in combinations(range(2**n),2):
        # Restrict to the charge conserving block (the source is neutral).
        if i.bit_count()!=j.bit_count():
            continue
        f=zeros(2**n)
        f[i,j]=1
        f[j,i]=-1
        X=kron(f,eye(2))
        old.append((X*H-H*X).vec())
        pert.append((X*V-V*X).vec())
    return SparseMatrix(Matrix.hstack(*old)),SparseMatrix(Matrix.hstack(*pert))


def cut(A,K,r):
    d=int(A.rows**.5)
    Y=Matrix.diag(*[1-2*((i//(d>>r))%2) for i in range(d)]).vec()
    lift=A*(A.T*A).inv()
    p=Y-lift*(A.T*Y)
    assert A.T*p==zeros(A.cols,1)
    B=A+K
    v=Y-B*((B.T*B).inv()*(B.T*Y))
    u=p
    accum=p
    energy=Q(0)
    for m in range(1,8):
        assert B.T*accum==K.T*u
        assert (p.T*(u-p))[0]==0
        energy+=((u-p).T*(u-p))[0]/d
        assert (u.T*u)[0]/d <= (p.T*p)[0]/d+energy
        assert ((accum-m*p).T*(accum-m*p))[0]/d <= m*energy
        u=p-lift*(K.T*u)
        accum=accum+u
    return (Y.T*p)[0]/d,(Y.T*v)[0]/d,energy/7


def demo():
    # Rational test fields, not presented as samples of the golden chain.
    h=[Q(3,4),-Q(1,3),Q(5,8),Q(7,5),-Q(2,7)]
    for b in (1,2):
        shift=[-v/2 if i<b else 0 for i,v in enumerate(h)]
        old=new=1
        for n in range(2,5):
            A,K=local(h,shift,n)
            p,q,loss=cut(A,K,3)
            assert 0<p<=old and 0<q<=new
            old,new=p,q
            print(b,n,A.cols,'old, new, cost squared:',float(p),float(q),float(loss))
    # The one-site input already detects a missing crossing bond at h1=0.
    X=Matrix([[0,1],[-1,0]])
    H=hamiltonian([0])
    assert H*X-X*H==zeros(2)
    Y=kron(X,eye(2))
    H=hamiltonian([0,Q(7,4)])
    C=H*Y-Y*H
    assert (C.T*C).trace()/4==Q(1,2)
    print("missing bond: zero vs 1/2")


if __name__=='__main__':
    if not __debug__:raise ValueError("enable assertions")
    demo()
