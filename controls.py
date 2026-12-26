"""Independent polynomial moments and rejected witnesses."""
from copy import deepcopy
from check import *
from elliptic import descent,positive
from sympy import QQ,Poly,Symbol

trials=json.loads(Path('examples.json').read_text())
x=Symbol('x')
count=0
for d in trials:
    a,c,m=test(d,False)
    def poly(L):return Poly(sum(F(b)*x**(j+5) for j,b in L),x,domain=QQ)
    u=poly(d['u']);v=poly(d['v'])
    def reverse(P):return Poly(sum(P.nth(j)*x**(10-j) for j in range(11)),x,domain=QQ)
    def norm(P):return (P*reverse(P)).nth(10)
    def D(P):return Poly(x,x)*P.diff()+P*(F(d['nu'])-5)
    z=u*reverse(v)
    var=(z*v*reverse(u)).nth(20)-z.nth(10)**2
    A=norm(D(u))+norm(u)*F(d['k'])
    B=norm(D(v))+norm(v)*F(d['k'])
    need(var==m and A*B/var==a and a>F(d['k']))
    for bad in [d,dict(d,budget=d['k']),dict(d,budget=str(a)),dict(d,u=[[1,'1']],v=[[1,'1']])]:
        try:test(bad,bad==d)
        except ValueError:count+=1
        else:raise ArithmeticError('invalid comparison accepted')
bad=[dict(d,**{key:value}) for key,value in [('u',[]),('v',[[0,'0']]),('nu','-1/2'),('k','1/4'),
     ('k','0'),('budget',True),('u',[[True,'1']]),('v',[[0,'1'],[0,'2']]),('u',[[2,'-1']]),('extra',1)]]
for row in bad:
    try:test(row,False)
    except ValueError:count+=1
    else:raise ArithmeticError('malformed comparison accepted')
print('polynomial moments agree on five examples,',count,'negative tests rejected')
need(not positive(F(193,1000),F(193,1000),F(60,1000)))
try:descent(F(193,1000),F(38,1000))
except ValueError:print('exclusion and inclusion tests do not pass with amplitudes exchanged')
else:raise ArithmeticError('incorrect determinant sign accepted')
