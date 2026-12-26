"""Symbolic checks of the global first-harmonic bound, local Hessian and slow expansion."""
import sympy as s
from check import need

x,y=s.symbols('x y')
u=x/(2+2*x);k=y/(4+4*y)
def A(t):
    d=(1+t)**2+k
    return d*(d*((2+t)**2-s.Rational(1,2))-k)
d=(1+u)**2+k
w=(u*(1+u)+k)**2*A(-u)*A(u)-d*k**2*(A(-u)+A(u))
for r in [w,A(-u),A(u)]:
    f=s.cancel(r)
    p,q=map(lambda a:s.Poly(a,x,y),s.fraction(f))
    need(min(p.coeffs())>0 and min(q.coeffs())>0)
    need(p.eval(x,0).as_expr()!=0 and p.degree(x)==q.degree(x))
    print('positive polynomial',p.degree_list(),'terms',len(p.coeffs()))

t,n=s.symbols('t n')
k=t*(1-t)
D=lambda n:n*n+(2*n+1)*t
g=lambda n:D(n)*D(n-1)-k
need(s.expand(g(n)-n**2*(n+2*t-1)**2)==0)
def c(j):return t*D(j-1)/g(j)+(1-t)*D(-j)/g(-j)
def h(j):return k*(1/g(j)+1/g(-j))
need(s.cancel(c(1)-s.Rational(1,2))==0)
for j in [-2,2]:
    r=1-c(j)-h(j)
    f=s.cancel(r.subs(t,u))
    p,q=map(lambda a:s.Poly(a,x),s.fraction(f))
    need(min(p.all_coeffs())>=0 and min(q.all_coeffs())>0)
    print('Hessian row gap',j,s.factor(f))

a,b,r,l=s.symbols('a b r l')
Z={1:a,-1:b}
def z(m):return Z.get(m,0)
def H(m):return {2:r,-2:l}.get(m,0)
def w(i,j):return H(i)*z(j)+z(i)*H(j)
indices=[-2,-1,1,2]
c3=sum((w(-i,j)*z(j-i)+z(-i)*z(j)*H(j-i))/s.Integer(i*j)**2
        for i in indices for j in indices)
c4=sum(sum(z(-i)*z(j-i)/s.Integer(i)**2 for i in indices)**2/s.Integer(j)**2
        for j in indices)
need(s.expand(c3-(a*a+a*b/2)*r-(b*b+a*b/2)*l)==0)
need(s.expand(c4-a*a*b*b/2)==0)
print('third and fourth order paths',s.factor(c3),s.factor(c4))
