"""Assemble K0,K1,K2 and a rational uniform Taylor certificate."""
import argparse
import csv
from math import comb
from pathlib import Path
import sympy as s
from task1_k2_geometry import angular, integrate, class_moment, full_overlap
from task1_k2_overlap import Z, one_cap_squared, two_caps_bounds, two_caps_numeric

E,L = s.symbols('e L')
C = s.Rational(1,705600)
NAMES = {'mass':(0,0,0),'U1':(1,0,0),'U2':(0,1,0),'V':(0,0,1),
         'U11':(2,0,0),'U12':(1,1,0),'U22':(0,2,0),
         'VU1':(1,0,1),'VU2':(0,1,1),'VV':(0,0,2)}


def at_tip(p,q):
    return integrate((('O','c',p),('c','T',q)),(('c','O','T'),))


def moments():
    one = one_cap_squared()+2*at_tip(4,2)
    tim = 2*at_tip(4,6)*at_tip(4,0)
    return ({name:class_moment(i,j,k,one,Z) for name,(i,j,k) in NAMES.items()},
            tim, float(tim)+two_caps_numeric(48))


def coefficients(rows):
    # Poisson derivatives are forward differences, independent endpoint thinning is (I+e*Delta)^m.
    b = [-1,9,-16,8,0,0,0,0]
    delta = [b]
    for _ in range(4):
        delta.append([y-x for x,y in zip(delta[-1],delta[-1][1:])])
    f,g,h = [[sum(comb(m,i)*E**i*delta[j+i][0] for i in range(m+1))
              for m in range(3)] for j in range(3)]
    assert h[2] == -35+168*E-165*E**2
    ans = [0]*3
    for a,b in rows['mass']:
        def m(key):
            return rows[key][a,b]
        ans[0] += (f[a]*f[b]-f[0]**2)*m('mass')
        ans[1] += ((g[a]*f[b]-g[0]*f[0])*m('U1')+(g[b]*f[a]-g[0]*f[0])*m('U2')
                   + E*g[a]*g[b]*m('V'))
        ans[2] += ((h[a]*f[b]-h[0]*f[0])*m('U11')/2
                   +(h[b]*f[a]-h[0]*f[0])*m('U22')/2
                   +(g[a]*g[b]-g[0]**2)*m('U12')
                   +E*(h[a]*g[b]*m('VU1')+h[b]*g[a]*m('VU2'))+E**2*h[a]*h[b]*m('VV')/2)
    ans = [s.Poly(a/C,E).as_expr() for a in ans]
    assert ans[0] == -800*E+270*E**2
    assert s.expand(165*ans[1]) == 43084*E-14868*E**2+826*E**3
    return ans


def bulk_derivative(n, *, absolute):
    """Bound integral v * int_0^1 B_theta^n Delta_1 Delta_2(bb) dtheta."""
    b = [-1, 9, -16, 8] + [0]*8
    dif = [b]
    for _ in range(n+1):
        dif.append([y-x for x,y in zip(dif[-1], dif[-1][1:])])
    result = 0
    for h in range(n+1):
        for i in range(n-h+1):
            j = n-h-i
            products = [x*y for x in dif[i+h+1] for y in dif[j+h+1]]
            maximum = max(map(abs,products)) if absolute else max(products)
            # Allocate each extra v to u or w via v <= min(u,w).
            p,q = i,j
            for _ in range(h):
                if p <= q:
                    p += 1
                else:
                    q += 1
            factor = s.Rational(comb(n,h)*comb(n-h,i),h+1)
            result += factor * E**h * maximum * full_overlap(p,q)
    return s.expand(result)


def remainder():
    norm = [16,25,49,84,165]
    shift = 0
    for i in range(4):
        j = 3-i
        steps = (('a','O','c'),('b','c','T'),('d','c','T'),('c','O','T'))
        m = 2*integrate((('a','b',2*i),('c','d',2*j)),steps)
        shift += 2*comb(3,i)*norm[i+1]*norm[j]*m

    return (shift+3*bulk_derivative(2,absolute=True))/(6*C), bulk_derivative(3,absolute=True)/(24*C)


def upper_remainder():
    b = [-1,9,-16,8]+[0]*10
    dif = [b]
    for _ in range(4):
        dif.append([y-x for x,y in zip(dif[-1],dif[-1][1:])])
    q0,q1 = 0,0
    from functools import lru_cache
    @lru_cache(None)
    def moment(i,j):
        return class_moment(i,j,0,0,Z)
    for i in range(4):
        j = 3-i
        for (a,h),mass in moment(i,j).items():
            if a+h==0:
                continue
            def increment(x,y,full):
                def product(x,y):
                    return dif[i][x]*dif[j][y]
                if full:
                    return product(x+a,y+h)-product(x,y)
                return a*(product(x+1,y)-product(x,y))+h*(product(x,y+1)-product(x,y))
            for full,weight in [(False,1-E),(True,E)]:
                sup = max(increment(x,y,full) for x in range(5) for y in range(5))
                # A = u Delta_1 + (w-z+z T_1) Delta_2; at most j free T_1 steps.
                empty = max(increment(l,0,full) for l in range(j+1))
                q0 += weight*comb(3,i)*mass*empty
                q1 += weight*comb(3,i)*(sup-empty)*(moment(i+1,j)[a,h]+moment(i,j+1)[a,h])
    bulk = bulk_derivative(2,absolute=False)
    return s.expand(q0/(6*C)+bulk/(2*C)),s.expand(q1/(24*C))


def third_derivative_bound(cubic, quartic):
    # (t psi)''' = 3 psi'' + t psi'''; integration of the Taylor
    # remainder for t psi itself only needs psi''.
    return 6*cubic + L*(24*quartic + bulk_derivative(3,absolute=False)/C)


def upper_poly(ans,tim):
    zmax = tim + two_caps_bounds()[1]
    # Machin pi/4=4 atan(1/5)-atan(1/239); alternating Taylor endpoints.
    def atan(q,n):
        return sum(s.Rational((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(n))
    low = 16*atan(5,16)-4*atan(239,17)
    high = 16*atan(5,17)-4*atan(239,16)
    poly = 0
    for (i,),c in s.Poly(ans[2],E).terms():
        assert c.coeff(Z)>=0
        poly += E**i*c.subs(Z,zmax).subs(s.pi**2,(high if c.coeff(s.pi**2)>=0 else low)**2)
    return poly


def bernstein(poly,X,Y):
    p = s.Poly(poly,X,Y)
    n,m = p.degree(X),p.degree(Y)
    return [sum(c*s.Rational(comb(i,k),comb(n,k))*s.Rational(comb(j,l),comb(m,l))
                for (k,l),c in p.terms() if k<=i and l<=j)
            for i in range(n+1) for j in range(m+1)]


def certificate(ans,tim):
    a,b = remainder()
    print('absolute remainder bound:',a,'*L^3 +',b,'*L^4 (units e*C)')
    k2 = upper_poly(ans,tim)
    a,b = upper_remainder()
    print('one-sided cubic and quartic coefficients',a,b)
    print('integral v*u*w',full_overlap(1,1),'integral v*u^2*w',full_overlap(2,1))
    print("K'''/(e*C) upper",s.collect(s.expand(third_derivative_bound(a,b)),L))
    upper = s.cancel((ans[0]+ans[1]*L+k2*L**2)/E)+a*L**3+b*L**4
    print('one-sided R/(e*C) <=',s.factor(a)*L**3+s.factor(b)*L**4)
    endpoint = s.Poly(upper.subs(E,1),L)
    roots = [r for r,m in endpoint.intervals(eps=s.Rational(1,10**12)) if r[0]>0]
    assert len(roots)==1
    lo,hi = roots[0]
    limit = s.floor(lo*10**9)/10**9
    # Show positivity of both partials up to an outer bound for the putative crossing.
    for var in (E,L):
        minimum = min(bernstein(s.diff(upper,var).subs(L,hi*L),E,L))
        print('Bernstein minimum',var,'>',s.floor(minimum))
        assert minimum > 0
    assert endpoint.eval(limit)<0
    print('U(1,2)',float(endpoint.eval(2)))
    print('endpoint root interval',lo,hi,'closed L*',limit,float(limit))
    return limit


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--write-csv',action='store_true')
    args = p.parse_args()
    rows,tim,zval = moments()
    assert (angular(0,2,0),angular(0,2,1),angular(1,1,0),angular(1,0,0),angular(2,0,0)) == (
        s.Rational(3,10),-s.Rational(1,30),s.Rational(1,10),s.Rational(1,6),s.Rational(1,20))
    assert sum(rows['V'].values())==s.Rational(1,1455300)
    assert sum((a+b)*(rows['U1'][a,b]+rows['U2'][a,b]) for a,b in rows['mass'])==s.Rational(529,72765000)
    data = Path(__file__).resolve().parents[1]/'data'
    with (data/'task1_round4_weighted_moments.csv').open() as f:
        for r in csv.DictReader(f):
            case = int(r['m1']),int(r['m2'])
            for k in ('U1','U2','V'):
                if case!=(0,0) or k=='V':
                    assert rows[k][case]==s.Rational(r[k])
    ans = coefficients(rows)
    for i,p in enumerate(ans):
        print('K%d/C'%i,p)
    for e in (1,s.Rational(1,2),s.Rational(1,10)):
        print('K2/C',e,ans[2].subs({Z:zval,E:e}).evalf(14))
    for case in sorted(rows['mass']):
        print(case,*[rows[k][case] for k in list(NAMES)[4:]])
    certificate(ans,tim)
    if args.write_csv:
        with (data/'task1_k2_moments.csv').open('w',newline='',encoding='utf-8') as f:
            writer = csv.writer(f)
            writer.writerow(['m1','m2','moment','exact','value'])
            for case in sorted(rows['mass']):
                for k in list(NAMES)[4:]:
                    val = rows[k][case]
                    writer.writerow([*case,k,val,val.subs(Z,zval).evalf(16)])


if __name__=='__main__':
    main()
