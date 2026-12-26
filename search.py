import numpy as np
from scipy.optimize import minimize
def scan(n):
 N=2*n+1
 freq=np.arange(-n,n+1)
 def obj(x):
    u,v=x[:-2].reshape((2,N));nu,k=x[-2:]
    q=np.convolve(u,v[::-1]);q[2*n]=0
    D=(freq+nu)**2+k
    E=np.stack([u,v])**2
    a,b=E@D
    F=q@q
    f=F*k/(a*b)
    du=np.correlate(q,v[::-1],'valid')
    dv=np.correlate(q,u,'valid')[::-1]
    grad=np.r_[2*du/F-2*u*D/a,2*dv/F-2*v*D/b,-2*((E[0]/a+E[1]/b)@(freq+nu)),1/k-E[0].sum()/a-E[1].sum()/b]
    return -f,-grad*f
 rng=np.random.default_rng(8)
 for i in range(100):
    u=rng.normal(size=(2,N))/(1+freq**2)
    x=np.r_[u.ravel(),rng.uniform(0,.5),rng.uniform(.002,.25)]
    r=minimize(obj,x,jac=True,bounds=[(None,None)]*(2*N)+[(0,.5),(.005,.25)],method='L-BFGS-B',options={'ftol':1e-14,'gtol':1e-11})
    print(i,-r.fun,r.x[-2:])
    if r.fun< -1.00000001:
        print(r.x);break
scan(6)
