from itertools import combinations
from math import pi
import json
import numpy as np
from scipy.optimize import brentq

rng=np.random.default_rng(906)
times=np.array([0.,.25,.5,.75])
locations=np.array([[0.,0,0],[2.,0,0],[0,2.,0],[0,0,2.]])
horizon=3.
pairs=list(combinations(range(4),2))
truth=np.array([np.linalg.norm(locations[i]-locations[j]) for i,j in pairs])

def invert(count,remainders,i,j):
    L,R=remainders[i],remainders[j]
    a,mean=abs(L-R),(L+R)/2
    def volume_over_pi(r):
        delta=mean-r/2
        return ((r-a*a/r)*delta**3+delta**4)/3 if r else delta**4/3
    assert 0<=count<=volume_over_pi(a)+1e-12
    return brentq(lambda r:volume_over_pi(r)-count,a,2*mean)

assert abs(invert(5/6,[2.5,1.5],0,1)-2)<1e-10
assert abs(np.linalg.det(4*np.eye(3)-np.outer(times[1:],times[1:]))-50)<1e-12
out=[]
for density in (10,30,90):
    errors=[]
    vols=[]
    for draw in range(24):
        n=rng.poisson(density*10**3*horizon)
        x=rng.uniform(-4,6,size=(n,3))
        t=rng.uniform(0,horizon,size=n)
        dt=t[:,None]-times
        after=(dt>0)&(np.sum((x[:,None,:]-locations)**2,axis=2)<=dt**2)
        individual=after.sum(axis=0)
        remainders=(3*individual/(pi*density))**.25
        readings=[invert((after[:,i]&after[:,j]).sum()/(pi*density),remainders,i,j)
                  for i,j in pairs]
        errors.extend(abs(np.asarray(readings)-truth))
        d2=np.zeros((4,4))
        for (i,j),r in zip(pairs,readings):
            d2[i,j]=d2[j,i]=r*r-(remainders[i]-remainders[j])**2
        G=(d2[0,1:,None]+d2[0,None,1:]-d2[1:,1:])/2
        if np.linalg.eigvalsh(G)[0]>0:
            vols.append(abs(np.sqrt(np.linalg.det(G))/np.sqrt(50)-1))
    out.append(dict(density=density,valid=len(vols),edge_mae_median=float(np.median(errors)),
                    volume_relative_error_median=float(np.median(vols))))
print(json.dumps(out,indent=2))
