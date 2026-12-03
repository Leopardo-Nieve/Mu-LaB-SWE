import sys; sys.path.insert(0, sys.argv[1]); import numpy as np, vn2
g=vn2.g; EX,EY,OM=vn2.EX,vn2.EY,vn2.OM
def step(f,p):
    e,tau,dx,sch=p['e'],p['tau'],p['dx'],p['scheme']; dt=dx/e; ex,ey=EX*e,EY*e
    h=f.sum(0); Fx,Fy=vn2.link_forces(h,dx)
    if p.get('nograv'): Fx*=0; Fy*=0
    Fn=0.5*(Fx[0]+Fx[4])
    shift = sch in ('bg','gzs')
    u=((ex[:,None]*f).sum(0)+(dt/2*Fn if shift else 0))/h
    fe=vn2.feq(h,u,e); fs=f-(f-fe)/tau; gp=1-1/(2*tau)
    for a in range(8):
        ea2=ex[a]**2+ey[a]**2; eF=ex[a]*Fx[a]+ey[a]*Fy[a]; eu=ex[a]*u
        uF=u*Fx[a]
        if sch=='wfm': S=3*OM[a]/ea2*eF
        elif sch=='bg': S=gp*3*OM[a]/ea2*eF
        elif sch=='lm': S=3*OM[a]*((eF-uF)/ea2+3*eu*eF/ea2**2)
        elif sch=='gzs': S=gp*3*OM[a]*((eF-uF)/ea2+3*eu*eF/ea2**2)
        fs[a]+=dt*S
    for a in range(8): fs[a]=np.roll(fs[a],int(EX[a]))
    return fs
def rho(p,u0,N=16,h0=2.0,eps=1e-7):
    f0=vn2.feq(np.full(N,h0),np.full(N,u0),p['e']); b=step(f0,p); n=f0.size; J=np.empty((n,n))
    for i in range(n):
        d=np.zeros(n); d[i]=eps; J[:,i]=(step(f0+d.reshape(f0.shape),p)-b).ravel()/eps
    w,V=np.linalg.eig(J); i=np.abs(w).argmax()
    k=np.abs(np.fft.fft(V[:,i].reshape(9,N).sum(0)))[:N//2+1].argmax()
    return np.abs(w[i]),k
hs=2.6666666666666667
for sch in ['wfm','lm','bg','gzs']:
  for ng in [False,True]:
    out=[]
    for tau,S in [(0.6,1.5),(0.8,1.5),(1.3,1.5),(0.8,3.0)]:
        e=S*np.sqrt(g*hs)
        r=[rho(dict(e=e,tau=tau,dx=0.1,scheme=sch,nograv=ng),u0) for u0 in [0.0,0.5,1.0]]
        out.append(" ".join(f"{x[0]:.5f}" for x in r)+f" [k={r[-1][1]}]")
    print(f"{sch:3s} {'NO GRAVITY' if ng else 'gravity   '}: "+" | ".join(out))
print("blocks: (tau,S)=(.6,1.5) (.8,1.5) (1.3,1.5) (.8,3); in each, rho at u0=0, .5, 1; k = wavenumber of worst mode at u0=1 (8 = 2dx)")
