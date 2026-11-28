"""Two spacelike witnesses in a four-dimensional Alexandrov interval."""
import math
from functools import lru_cache
import numpy as np
import sympy as s

x,y,z,w = s.symbols('x y z w', nonnegative=True)
C = 1+x+y
D = 1+z+w
Z = s.Symbol('Z')  # Total integral of v**2, including the timelike part.


def beta2(i,j,n):
    return s.factorial(i)*s.factorial(j)*s.factorial(n-i-j-3)/s.factorial(n-1)


def rectangle(poly,n):
    # A=1+x+w, B=1+y+z. Integrals factor across these two variable pairs.
    return sum(c*beta2(i,l,n)*beta2(j,k,n)
               for (i,j,k,l),c in s.Poly(poly,x,y,z,w).terms())


def one_cap_squared():
    n = 9
    regular = rectangle((x*y)**4*(C+4)*D,n)
    # Integrate z,w, then map x,y to X=x/(1+x), Y=y/(1+y).
    # 1/(1-XY) produces a diagonal zeta(2) and off-diagonal harmonics.
    X = s.Symbol('X')
    p = s.Poly(X**4*(1-X)**3,X)
    q = s.Poly(X**4*(1-X)**2,X)
    residual = 0
    for (i,),a in p.terms():
        for j in range(8):
            b = p.nth(j)+s.Rational(2,7)*q.nth(j)
            kernel = (s.zeta(2)-s.harmonic(i,2) if i==j
                      else (s.harmonic(i)-s.harmonic(j))/(i-j))
            residual += a*b*kernel
    return (s.Rational(288,18)*(regular+4*residual/64)).expand()


def two_caps_bounds():
    # For d=1, C,D>=1. Bound each factor C+4+4/C before integration.
    common = s.Rational(288,26)*(x*y*z*w)**4
    return tuple(rectangle(common*(C+j)*(D+j),13) for j in (4,8))


def two_caps_numeric(order=24):
    """Spacelike part only. Gauss quadrature is diagnostic."""
    nodes,weights = np.polynomial.legendre.leggauss(order)
    nodes,weights = (1+nodes)/2,weights/2
    u,v = np.meshgrid(nodes,nodes,indexing='ij')
    ww = weights[:,None]*weights[None,:]*(u*(1-u)*v*(1-v))**4
    total = 0.
    for a,wa in zip(nodes,weights):
        for b,wb in zip(nodes,weights):
            # x+w=a/(1-a), y+z=b/(1-b), with independent splits u,v.
            c = 1+a/(1-a)*u+b/(1-b)*v
            d = 1+a/(1-a)*(1-u)+b/(1-b)*(1-v)
            total += (wa*wb*(a*b)**9*((1-a)*(1-b))**2
                      * np.sum(ww*(c+4+4/c)*(d+4+4/d)))
    return total*288/26


def dirichlet(powers):
    return s.prod(s.factorial(i) for i in powers)/s.factorial(sum(powers)+4)


@lru_cache(None)
def series_term(i,j,k,l):
    """Exact nonnegative (i,j,k,l) term of the spacelike part of Z.

    On d+x+y+z+w=1 expand A^-13 B^-13 C^-1 D^-1 by Tonelli.
    Intended for exact specifications and small-index checks.
    """
    d = s.Symbol('d')
    poly = (d**3*(x*y*z*w)**4*(3*d+x+y)**2*(3*d+z+w)**2
            *(y+z)**i*(x+w)**j*(z+w)**k*(x+y)**l)
    return (s.Rational(288,26)*math.comb(12+i,12)*math.comb(12+j,12)
            *sum(c*dirichlet(p) for p,c in s.Poly(poly,d,x,y,z,w).terms()))
