"""The drive in its two real coordinates and the lowest Bloch eigenvalue."""
import numpy as np
import matplotlib.pyplot as plt
from scipy.linalg import eigh_tridiagonal
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,
   'axes.spines.right':False,'axes.edgecolor':'#b2bec7','text.color':'#16304A',
   'axes.labelcolor':'#16304A','xtick.color':'#365064','ytick.color':'#365064'})
fig,(ax,bx)=plt.subplots(1,2,figsize=(10.6,3.35),width_ratios=[.91,1.7],layout='constrained')
T=np.linspace(0,2*np.pi,501)
N=12
u=np.linspace(.09,.3,251)
j=np.arange(-N,N+1)
for a,b,c,name in [(.398,.038,'#00685E','No bounded mode'),(.4,0,'#6F8099','Uniform rotation'),(.398,.060,'#C35625','All motions bounded')]:
    st='--' if not b else '-'
    ax.plot((a+b)*np.cos(T),(a-b)*np.sin(T),st,c=c,lw=1.7)
    def lowest(t):
        d=(j+t)**2+.16
        def value(k):
            e=np.where((j[1:]+k)%2==0,a,b)
            return eigh_tridiagonal(d,e,select='i',select_range=(0,0),eigvals_only=True)[0]
        return min(value(0),value(1))
    bx.plot(u,[1000*lowest(t) for t in u],st,c=c,lw=2,label=name)
ax.set(aspect='equal',xlabel='Real drive',ylabel='Imaginary drive',xticks=[-.4,0,.4],yticks=[-.4,0,.4])
ax.set_title('A    Quadrupole drive',loc='left',fontweight='bold',fontsize=11)
bx.set_title('B    First spectral band near contact',loc='left',fontweight='bold',fontsize=11)
bx.axhline(0,color='#687480',lw=.8)
bx.set(xlabel='Floquet frequency',ylabel='Lowest eigenvalue  ×  1000',xlim=(.09,.3),ylim=(-.8,4.8))
bx.legend(frameon=False,fontsize=9,loc='upper center')
for p in (ax,bx):p.set_axisbelow(True);p.grid(color='#dce5ed',lw=.5)
fig.savefig('band.png',dpi=220)
