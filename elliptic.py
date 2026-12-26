"""Interval exclusion and four-multiplier inclusion for an elliptically polarized drive."""
from fractions import Fraction as F
from check import need
k=F(4,25)
a=F(398,1000)
N=4

def positive(l,r,b):
    # Guaranteed lower bound on the discarded tails and Schur correction.
    L=(N+F(1,2))**2+k-a-b
    need(L>0)
    for shift in [0,1]:
        prev=None
        for n in range(-N,N+1):
            upper=a if (n+shift)%2==0 else b  # from n-1 to n
            lower=a+b-upper                  # from n to n+1
            p=(n+(r if n<0 else l))**2+k
            p-=upper**2/(L if n==-N else prev)
            if n==N:p-=lower**2/L
            if p<=0:return False
            prev=p
    return True

def certify(l,r,b,depth=0):
    need(depth<30)
    if positive(l,r,b):return 1
    m=(l+r)/2
    return certify(l,m,b,depth+1)+certify(m,r,b,depth+1)

def descent(t,b):
    # Finite principal minors with the stronger central edge.
    prev=F(1)
    current=(-N+t)**2+k
    for n in range(-N+1,N+1):
        prev,current=current,((n+t)**2+k)*current-(a if n%2==0 else b)**2*prev
    need(current<0)
    return current

if __name__=='__main__':
    b=F(38,1000)
    need(a*a+b*b<k<(a+b)**2)
    print('excluded at b=0.038, certified subintervals',certify(F(),F(1,2),b))
    b=F(60,1000)
    need(positive(F(),F(),b) and positive(F(1,2),F(1,2),b))
    print('stable at b=0.060, test determinant',float(descent(F(193,1000),b)))
