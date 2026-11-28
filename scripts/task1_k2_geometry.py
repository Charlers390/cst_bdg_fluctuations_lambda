"""Polynomial integration in 4D subdiamonds; all squared distances use (+---)."""
from functools import lru_cache
from math import comb, factorial
import sympy as s
from task1_round4_weighted_moments import M


def d(a,b):
    if a == b:
        return s.S.Zero
    if {a,b} == {'O','T'}:
        return s.S.One
    return s.Symbol(''.join(sorted([a,b])))


def dot(origin,a,b):
    return (d(origin,a)+d(origin,b)-d(a,b))/2


@lru_cache(None)
def angular(i,n,k):
    # E[(Y^2)^i (Y.V)^n] in a unit rest diamond, coefficient of
    # (p.V)^(n-2k) (p^2 V^2)^k, with an additional (p^2)^i.
    result = 0
    for h in range(k,n//2+1):
        # Ordered null coordinates X,Y=X*r: density 12 X^3 (1-r)^2.
        radial = sum(comb(n-2*h,j)*s.beta(i+j+1,2*h+3).expand(func=True)
                     for j in range(n-2*h+1))
        moment = 12*radial/(2**n*(4+2*i+n))
        result += s.Rational(comb(n,2*h)*comb(h,k)*(-1)**k,2*h+1)*moment
    return result


@lru_cache(None)
def contractions(lo,hi,labels,k):
    if not labels:
        return s.S.One if k == 0 else s.S.Zero
    if 2*k > len(labels):
        return s.S.Zero
    a, rest = labels[0], labels[1:]
    result = dot(lo,hi,a)*contractions(lo,hi,rest,k)
    if k:
        for i,b in enumerate(rest):
            result += dot(lo,a,b)*contractions(lo,hi,rest[:i]+rest[i+1:],k-1)
    return result


@lru_cache(None)
def tensor(lo,hi,i,labels):
    n = len(labels)
    result = 0
    for k in range(n//2+1):
        count = factorial(n)//(factorial(n-2*k)*2**k*factorial(k))
        result += (angular(i,n,k)*d(lo,hi)**(i+k)*contractions(lo,hi,labels,k)/count)
    return result


@lru_cache(None)
def local(lo,hi,labels):
    # d(point,Q) = Y^2 + d(lo,Q) - 2 Y.(Q-lo).
    states = {(0,()):s.S.One}
    for q in labels:
        nxt = {}
        for (i,vs),c in states.items():
            for key,term in [((i+1,vs),c),((i,vs),c*d(lo,q)),
                             ((i,vs+(q,)),-2*c if q!=lo else 0)]:
                if term != 0:
                    nxt[key] = nxt.get(key,0)+term
        states = nxt
    return s.expand(d(lo,hi)**2*sum(c*tensor(lo,hi,i,vs) for (i,vs),c in states.items()))


def eliminate(expr, point, lo, hi):
    symbols = sorted((x for x in expr.free_symbols if point in x.name),key=str)
    if not symbols:
        return expr*d(lo,hi)**2
    result = 0
    for powers,coef in s.Poly(expr,*symbols).terms():
        labels = tuple(q for sym,n in zip(symbols,powers) for q in [sym.name.replace(point,'')]*n)
        result += coef*local(lo,hi,labels)
    return s.expand(result)


@lru_cache(None)
def integrate(powers,steps):
    expr = s.prod(d(a,b)**n for a,b,n in powers)
    for point,lo,hi in steps:
        expr = eliminate(expr,point,lo,hi)
    assert not expr.free_symbols
    return expr


def chain(order,edges):
    steps = tuple((x,'O',y) for x,y in zip(order,order[1:]+'T'))
    return integrate(edges,steps)


def class_moment(i,j,k,one_cap,total_vv):
    # Each index is a volume power, hence two squared-distance factors.
    abcd = (('a','b',2*i),('c','d',2*j))
    nested = s.Rational(M(j+k))*s.Rational(M(i+j+k+2))
    reversed_nested = s.Rational(M(i+k))*s.Rational(M(i+j+k+2))
    cross_edges = abcd+(('c','b',2*k),)
    cross = chain('acbd',cross_edges)+chain('cadb',abcd+(('a','d',2*k),))
    if k == 2:
        assert i+j == 0
        # a<c<z,z'<b,d.  Integrate a, then rescale the four future points.
        shifted = 2*integrate((('O','c',2),('c','T',8)),(('c','O','T'),))*one_cap
        reversed_shifted = shifted
        full = total_vv
    else:
        if k == 0:
            steps = (('a','O','c'),('b','c','T'),('d','c','T'),('c','O','T'))
            full = s.Rational(M(i))*s.Rational(M(j))
        else:
            steps = (('a','O','c'),('d','z','T'),('c','O','z'),('b','z','T'),('z','O','T'))
            full = full_overlap(i,j)
        shifted = 2*integrate(abcd,steps)
        reversed_shifted = 2*integrate((('a','b',2*j),('c','d',2*i)),steps)
    single = shifted-2*nested-cross
    reverse = reversed_shifted-2*reversed_nested-cross
    return {(2,0):nested,(0,2):reversed_nested,(1,1):cross,(1,0):single,
            (0,1):reverse,(0,0):full-nested-reversed_nested-cross-single-reverse}


def full_overlap(i,j):
    steps = (('a','O','z'),('c','O','z'),('b','z','T'),('d','z','T'),('z','O','T'))
    return integrate((('a','b',2*i),('c','d',2*j)),steps)
