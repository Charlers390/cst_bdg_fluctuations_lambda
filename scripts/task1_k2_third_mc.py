"""Direct unbiased generator estimate of K''' from jointly marked Poisson counts."""
import argparse
from math import comb

import numpy as np
from task1_k2_mc import pairs, prec, tau2, tip, transform
from task1_k2_exact import E, L, third_derivative_bound, upper_remainder

EPS = (1., .5, .1)
TIMES = (.5, 1., 1.5, 2.)


def probes(start, end, lo, hi, ids, rng):
    pts = start[ids] + transform((end-start)[ids], tip(len(ids),rng)[:,None])[:,0]
    return prec(lo[ids],pts) & prec(pts,hi[ids])


def marked_process(t, volume, start, end, lo, hi, rng):
    counts = rng.poisson(t*volume)
    ids = np.repeat(np.arange(len(volume)), counts)
    hit_ids = ids[probes(start,end,lo,hi,ids,rng)]
    return counts, hit_ids, rng.random(len(hit_ids))


def differences(e):
    table = np.zeros((3,4,5))
    for order in range(4):
        b = np.diff(np.array([-1,9,-16,8]+[0]*9),n=order)
        for m in range(3):
            for k in range(m+1):
                table[m,order] += comb(m,k)*e**k*(1-e)**(m-k)*b[k:k+5]
    return table


def block(size, rng, tables):
    a,b = pairs(size,rng)
    c,d = pairs(size,rng)
    active = prec(a,d) & prec(c,b)
    a,b,c,d = (x[active] for x in (a,b,c,d))
    u,w = tau2(a,b)**2,tau2(c,d)**2
    m = (prec(a,c)&prec(c,b)).astype(int)+(prec(a,d)&prec(d,b))
    h = (prec(c,a)&prec(a,d)).astype(int)+(prec(c,b)&prec(b,d))
    n = len(u)
    start,end,lo,hi = [np.where((u<w)[:,None],x,y)
                       for x,y in [(a,c),(b,d),(c,a),(d,b)]]
    inner = 8
    hits = probes(start,end,lo,hi,np.repeat(np.arange(n),inner),rng).reshape(n,inner).sum(axis=1)
    vp = [np.ones(n)]
    for k in range(3):
        vp.append(vp[-1]*np.minimum(u,w)*(hits-k)/(inner-k))
    out = np.empty((len(EPS),len(TIMES)))
    for ti,t in enumerate(TIMES):
        n1,id1,mark1 = marked_process(t,u,a,b,c,d,rng)
        n2,id2,mark2 = marked_process(t,w,c,d,a,b,rng)
        for ei,e in enumerate(EPS):
            # Replace the independent second shared stream with the first.
            nj = n2-np.bincount(id2[mark2<e],minlength=n)+np.bincount(id1[mark1<e],minlength=n)
            f = tables[ei]
            one = f[m,:,np.minimum(n1,4)]
            two = f[h,:,np.minimum(nj,4)]
            base1 = f[0,:,np.minimum(n1,4)]
            base2 = f[0,:,np.minimum(n2,4)]
            total = 0.
            for k in range(4):
                for i in range(4-k):
                    j = 3-k-i
                    product = one[:,i+k]*two[:,j+k]
                    if k == 0:
                        product -= base1[:,i]*base2[:,j]
                    total += comb(3,k)*comb(3-k,i)*np.sum(u**i*w**j*e**k*vp[k]*product)
            out[ei,ti] = total*1764/(size*e)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--blocks',type=int,default=512)
    parser.add_argument('--size',type=int,default=8192)
    parser.add_argument('--seed',type=int,default=482193)
    args = parser.parse_args()
    assert args.blocks >= 2 and args.size>0
    rng = np.random.default_rng(args.seed)
    tables = [differences(e) for e in EPS]
    blocks = np.array([block(args.size,rng,tables) for _ in range(args.blocks)])
    means = blocks.mean(axis=0)
    ses = blocks.std(axis=0,ddof=1)/np.sqrt(args.blocks)
    upper = third_derivative_bound(*upper_remainder())
    print('N',args.blocks*args.size,'blocks',args.blocks,'seed',args.seed)
    print('eps time K3/(eps*C) SE pointwise_upper')
    for i,e in enumerate(EPS):
        for j,t in enumerate(TIMES):
            bound = float(upper.subs({E:e,L:t}))
            print(e,t,'%.6f %.6f %.6f'%(means[i,j],ses[i,j],bound))
            assert means[i,j]+3*ses[i,j] < bound


if __name__ == '__main__':
    main()
