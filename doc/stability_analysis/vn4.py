import sys; sys.path.insert(0, sys.argv[1]); import numpy as np, vn2
g=vn2.g; EX,EY,OM=vn2.EX,vn2.EY,vn2.OM
def step(f,p):
    e,tau,dx=p['e'],p['tau'],p['dx']; dt=dx/e; ex,ey=EX*e,EY*e
    h=f.sum(0); Fx,Fy=vn2.link_forces(h,dx); Fn=0.5*(Fx[0]+Fx[4])
    u=((ex[:,None]*f).sum(0)+dt/2*Fn)/h
    fe=vn2.feq(h,u,e); fs=f-(f-fe)/tau; gp=1-1/(2*tau)
    for a in range(8):
        ea2=ex[a]**2+ey[a]**2; eF=ex[a]*Fx[a]+ey[a]*Fy[a]; eu=ex[a]*u; uF=u*Fx[a]
        W=3*OM[a]/ea2 if p['w']=='li' else (1/(3*e*e) if a%2==0 else 1/(12*e*e))
        S=eF
        if 'uF' in p['terms']: S=S-uF
        if 'euF' in p['terms']: S=S+3*eu*eF/ea2
        fs[a]+=dt*gp*W*S
    for a in range(8): fs[a]=np.roll(fs[a],int(EX[a]))
    return fs
def rho(p,u0,N=16,eps=1e-7):
    f0=vn2.feq(np.full(N,2.0),np.full(N,u0),p['e']); b=step(f0,p); n=f0.size; J=np.empty((n,n))
    for i in range(n):
        d=np.zeros(n); d[i]=eps; J[:,i]=(step(f0+d.reshape(f0.shape),p)-b).ravel()/eps
    return np.abs(np.linalg.eigvals(J)).max()
hs=2.6666666666666667
for w in ['li','code']:
  for terms in [(),('uF',),('euF',),('uF','euF')]:
    out=[]
    for tau,S in [(0.6,1.5),(0.8,1.5),(1.3,1.5),(0.8,3.0)]:
        e=S*np.sqrt(g*hs); out.append(" ".join(f"{rho(dict(e=e,tau=tau,dx=0.1,w=w,terms=terms),u0):.5f}" for u0 in [0.5,1.0,1.5]))
    name='BG' if not terms else 'BG + '+' + '.join({'uF':'[-u.F]','euF':'[3(e.u)(e.F)/|e|^2]'}[t] for t in terms)
    print(f"weights={w:4s} {name:38s}: "+" | ".join(out))
print("blocks (tau,S)=(.6,1.5) (.8,1.5) (1.3,1.5) (.8,3); rho at u0=0.5,1,1.5")
