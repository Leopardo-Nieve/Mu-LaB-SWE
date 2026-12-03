# Faithful replica of the ORIGINAL code path (MLBSWE feq, centred link forces, GZS),
# 1-D periodic (Ly=1). State = (f, F_lag) because solution() uses force from the old h.
import numpy as np
g=9.81
EX=np.array([1,1,0,-1,-1,-1,0,1,0.]); EY=np.array([0,1,1,1,0,-1,-1,-1,0.])
OM=np.array([1/9,1/36,1/9,1/36,1/9,1/36,1/9,1/36,4/9])

def feq(h,u,e):
    f=np.empty((9,)+h.shape); eu=EX[:,None]*e*u
    for a in range(8):
        f[a]=OM[a]*h*(3*eu[a]/e**2+4.5*eu[a]**2/e**4-1.5*u*u/e**2)
    f[8]=h*(1-2*u*u/(3*e*e)); return f

def link_forces(h,dx):
    Fx=np.zeros((9,)+h.shape); Fy=np.zeros_like(Fx)
    for a in range(8):
        da,db=int(EX[a]),int(EY[a]); hn=np.roll(h,-da)
        Fx[a]=-g*0.5*(h+hn)*(hn-h)*da/dx; Fy[a]=-g*0.5*(h+hn)*(hn-h)*db/dx
    return Fx,Fy

def step(state,p):
    f,Fx_lag=state; e,tau,dx=p['e'],p['tau'],p['dx']; dt=dx/e; ex,ey=EX*e,EY*e
    h=f.sum(0)
    Fcorr = Fx_lag if p['lag'] else link_forces(h,dx)[0]
    u=((ex[:,None]*f).sum(0)+dt/2*0.5*(Fcorr[0]+Fcorr[4]))/h
    Fx,Fy=link_forces(h,dx)                     # update_body_force at start of next step
    fe=feq(h,u,e); gp=1-1/(2*tau); fs=f-(f-fe)/tau
    for a in range(8):
        ea2=ex[a]**2+ey[a]**2
        W = 3*OM[a]/ea2 if p['w']=='li' else (1/(3*e*e) if a%2==0 else 1/(12*e*e))
        eF=ex[a]*Fx[a]+ey[a]*Fy[a]; eu=ex[a]*u
        fs[a]+=gp*W*dt*((ex[a]-u)*Fx[a]+(ey[a]-0)*Fy[a]+3*eu*eF/ea2)
    for a in range(8): fs[a]=np.roll(fs[a],int(EX[a]))
    return (fs,Fx)

def rho(p,h0=2.0,u0=1.0,N=16,eps=1e-7):
    h=np.full(N,h0); f0=feq(h,np.full(N,u0),p['e']); F0=np.zeros((9,N))
    def pack(s): return np.concatenate([s[0].ravel(),s[1].ravel()])
    def unpack(v): return (v[:9*N].reshape(9,N),v[9*N:].reshape(9,N))
    x0=pack((f0,F0)); b=pack(step(unpack(x0),p)); n=x0.size; J=np.empty((n,n))
    for i in range(n):
        d=np.zeros(n); d[i]=eps; J[:,i]=(pack(step(unpack(x0+d),p))-b)/eps
    return np.abs(np.linalg.eigvals(J)).max()

if __name__=='__main__':
    hs=2.6666666666666667
    for w in ['code','li']:
      for lag in [True,False]:
        rows=[]
        for tau in [0.6,0.8,1.2]:
            for S in [1.5,3.0]:
                e=S*np.sqrt(g*hs)
                rows.append(max(rho(dict(e=e,tau=tau,dx=0.1,w=w,lag=lag),u0=u0) for u0 in [0.0,0.5,1.0,1.5]))
        print(f"weights={w:4s} lagged_force={str(lag):5s}: max rho over u0 = "+" ".join(f"{r:.5f}" for r in rows))
    print("columns: (tau,S) = (.6,1.5) (.6,3) (.8,1.5) (.8,3) (1.2,1.5) (1.2,3)")
