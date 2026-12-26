"""Exact test for Fourier witnesses. The drive is reconstructed by duality."""
from pathlib import Path
from fractions import Fraction as F
import json,sys

def need(b):
    if not b:raise ValueError("invalid or insufficient witness")

def frac(s):
    need(type(s) is str)
    return F(s)

def seq(x):
    need(type(x) is list and x)
    d={}
    for pair in x:
        need(type(pair) is list and len(pair)==2 and type(pair[0]) is int)
        i=pair[0]
        need(i not in d)
        d[i]=frac(pair[1])
        need(d[i]>0)
    return d

def test(d,challenge=True):
    need(type(d) is dict and set(d)=={'k','nu','budget','u','v'})
    k,t,p=[frac(d[a]) for a in ['k','nu','budget']]
    need(0<k<F(1,4) and 0<=t<=F(1,2) and p>0)
    if challenge:need(p==k)
    u,v=seq(d['u']),seq(d['v'])
    def energy(z):return sum(((i+t)**2+k)*a*a for i,a in z.items())
    c={}
    for i,a in u.items():
        for j,b in v.items():
            if i!=j:c[i-j]=c.get(i-j,0)+a*b
    mass=sum(x*x for x in c.values())
    need(p*mass>energy(u)*energy(v))
    # q_m = sqrt(p / mass) c_m is the overcritical drive.
    return energy(u)*energy(v)/mass,c,mass

if __name__=='__main__':
    if len(sys.argv)>1:
        r,c,m=test(json.loads(Path(sys.argv[1]).read_text()))
        print('strict counterexample, squared cost at most',r)
        print('unnormalized direction',c,'squared norm',m)
    else:
        for d in json.loads(Path('examples.json').read_text()):
            r,c,m=test(d,False)
            print('comparison trial',d['k'],d['budget'],'ratio',float(r),'Fourier lines',len(c))
