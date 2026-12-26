"""Diagnostics independent of the exact checks. Direct monodromy and Schur differences."""
from check import need
import numpy as np
import mpmath as mp
from scipy.integrate import solve_ivp

def monodromy(b,tol):
    a=.398
    def f(t,x):
        d=(a+b)*np.cos(t)
        h=(a-b)*np.sin(t)
        R=np.array([[.16-d,-h],[-h,.16+d]])
        y=x.reshape(4,4)
        return np.vstack((y[2:],R@y[:2])).ravel()
    sol=solve_ivp(f,[0,2*np.pi],np.eye(4).ravel(),method='DOP853',rtol=tol,atol=tol*.01)
    need(sol.success)
    return np.linalg.eigvals(sol.y[:,-1].reshape(4,4))
for b in [.038,.060]:
    a=monodromy(b,1e-11)
    u=monodromy(b,5e-14)
    need(all(min(abs(z-a))<1e-8 for z in u))
    x=sorted([abs(z) for z in u])
    if b<.04:need(x[1]<.99 and x[2]>1.01)
    else:need(max(abs(z-1) for z in x)<1e-10)
    print('ODE',b,'multipliers',sorted(str(complex(round(z.real,8),round(z.imag,8))) for z in u))

mp.mp.dps=115
r=mp.mpf
def kernel(k,nu,q):
    L=[(0,j) for j in (0,1)]+[(i,j) for i in range(-5,6) if i for j in (0,1)]
    H=mp.matrix(len(L))
    for i,(n,p) in enumerate(L):
        H[i,i]=(n+nu)**2+k
        for j,(m,b) in enumerate(L):
            if p!=b:H[i,j]=-q.get(n-m if p==0 else m-n,0)
    J=H[2:,2:]
    return H[:2,:2]-H[:2,2:]*(J**-1)*H[2:,:2]
e=r('1e-18')
for a,b in [(r(3)/5,r(4)/5),(1,0),(0,1)]:
    A,B,C,tau=r('.32'),r('.63'),r('.2'),r('.47')
    R=mp.sqrt(1-e**2*(A*A+B*B+C*C))
    q={1:e*a*R,-1:e*b*R,2:e*e*A,-2:e*e*B,3:e*e*C}
    S=kernel(e*e,e*e*tau,q)/e**4
    D=1+tau**2+r('.75')*(A*A+B*B)+8*C*C/9-a*a*b*b*r('.5')
    G=2*tau*(a*a-b*b)
    f=-(a*a+a*b*r('.5'))*A-(b*b+a*b*r('.5'))*B
    need(mp.norm(S-mp.matrix([[D-G,f],[f,D+G]]))<r('1e-16'))
print('three small-repulsion Schur comparisons within 1e-16')

for t in [r('.001'),r('.24'),r('.493')]:
    k=t*(1-t)
    h={2:r('.8'),0:0,-1:r('.3'),3:r('.4')}
    q={i:e*v for i,v in h.items()}
    q[1]=mp.sqrt(k-sum(v*v for v in q.values()))
    nu=t+e*r('.2')
    S=kernel(k,nu,q)
    # Eliminate all except u_0. At contact its squared weight is 1-t.
    val=(S[0,0]-S[0,1]**2/S[1,1])*(1-t)/e**2
    D=lambda n:n*n+(2*n+1)*t
    expected=(1-2*t)**2*r('.04')+sum(v*v for v in h.values())
    for j in [-2,-1,1,2]:
        x,y=h[1+j],h[1-j]
        expected-=(t*D(j-1)*x*x+(1-t)*D(j)*y*y+2*k*x*y)/(D(j)*D(j-1)-k)
    need(abs(val-expected)<r('1e-13'))
print('three direct Hessian comparisons within 1e-13')
