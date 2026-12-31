"""Independent checks of Tomasetti & Vogelstein 2015 printed statistics. Standard library only."""
from math import sqrt,atanh,tanh,lgamma,exp,log
n=31
def t_p(r,n):
    t=abs(r)*sqrt((n-2)/(1-r*r));v=n-2
    f=lambda x:exp(lgamma((v+1)/2)-lgamma(v/2))/sqrt(v*3.141592653589793)*(1+x*x/v)**(-(v+1)/2)
    N=200000;h=(400-t)/N;s=f(t)+f(400)
    for i in range(1,N): s+=f(t+i*h)*(4 if i%2 else 2)
    return t,2*s*h/3
for name,r in(("Pearson",.804),("Spearman",.81)):
    t,p=t_p(r,n);z=atanh(r);h=1.959964/sqrt(n-3)
    print(f"{name} r={r}: t={t:.3f} P={p:.3e} Fisher CI {tanh(z-h):.3f} to {tanh(z+h):.3f}; r^2={r*r:.3f}, CI squared {tanh(z-h)**2:.3f} to {tanh(z+h)**2:.3f}")
print("alimentary factor 4.82/0.20 =",4.82/.20)
