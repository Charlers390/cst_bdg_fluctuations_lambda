"""Exact null-coordinate moments used by the isolated-diagram expansion.

This prints the exact class moments already used in the epsilon-linear
coefficient calculation. It does not supply all second-L moments and does not
assemble K2 or a Taylor remainder.
"""
from fractions import Fraction as F
from collections import defaultdict
from pathlib import Path
import csv

X={(1,0):F(1)}
Y={(0,1):F(1)}
ONE={(0,0):F(1)}
def add(*terms):
    out=defaultdict(F)
    for coefficient, poly in terms:
        for power, value in poly.items(): out[power]+=coefficient*value
    return {power:value for power,value in out.items() if value}
def mul(p,q):
    out=defaultdict(F)
    for (i,j),a in p.items():
        for (k,l),b in q.items(): out[i+k,j+l]+=a*b
    return dict(out)
def power(p,n):
    out=ONE
    for _ in range(n): out=mul(out,p)
    return out
D=mul({(0,0):F(6)},power(add((1,X),(-1,Y)),2))
P=mul(X,Y)
FUT=mul(add((1,ONE),(-1,X)),add((1,ONE),(-1,Y)))
H=add((F(1,2),ONE),(F(-1,2),P),(F(-1,2),FUT))
def avg(poly):
    return sum(c/((i+1)*(j+1)) for (i,j),c in mul(D,poly).items())
def M(j):
    j=F(j); h=F(1,2)
    return h/(j+h)+14/(j+1)-3/(j+1)**2-9/(j+3*h)**2-14/(j+2)-3/(j+2)**2-h/(j+5*h)
def mon(p,q): return mul(power(P,p),power(FUT,q))
def main():
    W=add((avg(power(P,2)),mon(2,0)),(avg(power(FUT,2)),mon(0,2)),
          (2*avg(P)*avg(FUT)+4*(-2*F(3,10)*F(1,30)+4*F(1,30)**2),mon(1,1)),
          (4*F(3,10)**2,mul(H,H)),(2*F(1,10),mul(P,H)),(2*F(1,10),mul(FUT,H)))
    Exi=avg(power(P,2)); Exi2=avg(power(P,4))
    v_total=avg(mon(4,4))
    u120,u220=M(0)*M(3),M(1)*M(3); v20=u220
    u111=2*avg(mon(6,2))*Exi2; u211=u111
    v11=2*avg(mon(2,2))*avg(mon(6,2))
    u1m=2*avg(mul(mon(2,4),W)); u2m=2*avg(mon(2,6))*Exi
    v_m=2*avg(power(P,2))*avg(mon(4,4))
    u110=u1m-2*u120-u111; u210=u2m-2*u220-u211; v10=v_m-2*v20-v11
    v00=v_total-2*v10-2*v20-v11
    classes={(0,0):(F(0),F(0),v00),(1,0):(u110,u210,v10),(0,1):(u210,u110,v10),
             (2,0):(u120,u220,v20),(0,2):(u220,u120,v20),(1,1):(u111,u211,v11)}
    print("[exact] epsilon-linear class moments (U1,U2,V)")
    for key,values in sorted(classes.items()): print(key,*values)
    print("[exact] overlap sum",v_total,"exposure",2*(u1m+u2m))
    assert v_total==F(1,1455300)
    assert 2*(u1m+u2m)==F(529,72765000)
    output = Path(__file__).resolve().parents[1] / "data" / "task1_round4_weighted_moments.csv"
    with output.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(("m1", "m2", "U1", "U2", "V"))
        for (m1, m2), values in sorted(classes.items()):
            writer.writerow((m1, m2, *(str(value) for value in values)))
    print("[data] exact class moments saved to", output)
    print("[exact] moment identities PASS")
if __name__=="__main__": main()
