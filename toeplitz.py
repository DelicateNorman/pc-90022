"""Independent check of all interior entries and two Toeplitz limits."""
from itertools import product
from math import sqrt, cos, sin, pi
import numpy as np
from scipy.linalg import solve_banded
from scipy.integrate import quad
from pauli import basis, operators


def loss(a):
    return 2/3*(1-sqrt((a-.75)/(a+.75)))


def norm2(a):
    return .5/((a+.75)**1.5*(a-.75)**.5)


def test_gram(h):
    L=len(h)
    A,_=operators(h,1)
    odd,even=basis(L)
    J=[]
    for i in range(1,L-1):
        p=(0,)*i
        s=(0,)*(L-1-i)
        J.append((A[:,odd.index(p+(1,2)+s)]-A[:,odd.index(p+(2,1)+s)])*.5)
    J=np.array(J)
    g=J@J.T
    t=np.diag(1+.5*np.diff(h[1:])**2)
    t-=.375*(np.eye(L-2,k=-1)+np.eye(L-2,k=1))
    assert np.max(abs(t-g)) < 1.e-12
    for j in range(1,L):
        z=(0,)*j+(3,)+(0,)*(L-j)
        assert np.allclose(J[:,even[z]],[.5*((j==i)-(j==i+1)) for i in range(1,L-1)])


def demo():
    alpha=(sqrt(5)-1)/2
    for w in (0,.5,1,2,5,10):
        for phi in (0,.31,pi/3,4.05):
            test_gram(w*np.cos(2*pi*alpha*np.arange(5)+phi))
        u=(w*sin(pi*alpha))**2
        a=1+u
        D=loss(a)
        for j,y in ((1,D),(2,norm2(a))):
            v=quad(lambda x:.5*(1-cos(x))/(a-.75*cos(x))**j,0,pi,epsabs=1e-13)[0]/pi
            assert abs(v-y)<1e-12
        n=160
        l=np.zeros(n);l[n//2-1:n//2+1]=[-.5,.5]
        J=np.full((3,n),-.375);J[1]=a
        z=solve_banded((1,1),J,l)
        assert abs(z@l-D)<1e-13 and abs(z@z-norm2(a))<1e-13
        print(w,'zeroth and improved memory ceilings',1-D,1-D-.5*u*u*norm2(a)/(a+u+.75))
    print('24 Gram tests, 12 integrals, 6 finite sections passed')


if __name__=='__main__':
    if not __debug__:raise ValueError("enable assertions")
    demo()
