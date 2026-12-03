# Independent reference: 1D SWE, HLL + hydrostatic reconstruction (Audusse 2004), periodic, RK2.
import numpy as np, sys
g=9.81; L=2.0; N=int(sys.argv[1]); bath=float(sys.argv[2]); tend=float(sys.argv[3])
dx=L/N; x=(np.arange(N)+0.5)*dx; k=2*np.pi/L
zb=bath*0.3*np.sin(2*k*x)
import os
if os.environ.get('LAKE'): h=2.0-zb; q=0*h
else: h=2+(2/3)*np.sin(k*x); q=np.full(N,float(os.environ.get("Q","2.0")))
def flux(h,q):
    u=np.where(h>1e-12,q/h,0); return np.array([q,q*u+0.5*g*h*h])
def rhs(h,q):
    hp,qp=np.roll(h,-1),np.roll(q,-1); zp=np.roll(zb,-1)
    zf=np.maximum(zb,zp)
    hL=np.maximum(0,h+zb-zf); hR=np.maximum(0,hp+zp-zf)
    uL=q/h; uR=qp/hp
    UL=np.array([hL,hL*uL]); UR=np.array([hR,hR*uR])
    cL=np.sqrt(g*hL); cR=np.sqrt(g*hR)
    sL=np.minimum(uL-cL,uR-cR); sR=np.maximum(uL+cL,uR+cR)
    FL=flux(hL,hL*uL); FR=flux(hR,hR*uR)
    F=np.where(sL>=0,FL,np.where(sR<=0,FR,(sR*FL-sL*FR+sL*sR*(UR-UL))/(sR-sL)))
    # right-face pressure correction for cell i, left-face for cell i+1
    hLm=np.roll(hR,1)  # reconstructed h of cell i at its left face
    dq=-(F-np.roll(F,1,axis=1))/dx
    dq[1]+= -0.5*g*(h**2-hL**2)/dx + 0.5*g*(h**2-hLm**2)/dx
    return dq, np.max(np.abs(np.r_[sL,sR]))
t=0; out=[]
while t<tend:
    _,smax=rhs(h,q); dt=min(0.4*dx/smax,tend-t)
    d1,_=rhs(h,q); h1=h+dt*d1[0]; q1=q+dt*d1[1]
    d2,_=rhs(h1,q1); h=0.5*(h+h1+dt*d2[0]); q=0.5*(q+q1+dt*d2[1]); t+=dt
    Fr=np.abs(q/h)/np.sqrt(g*h); out.append((t,Fr.max(),np.abs(np.diff(np.r_[h,h[0]]+np.r_[zb,zb[0]])).max()/dx))
out=np.array(out)
for tt in [0.05,0.1,0.13,0.15,0.2,0.3,0.5,1.0,2.0]:
    if tt<=tend:
        i=np.searchsorted(out[:,0],tt); print(f"t={tt:5.2f}  Fr_max={out[i,1]:.3f}  max|d eta/dx|={out[i,2]:.2f}")
print("peak Fr over run:",out[:,1].max().round(3),"at t=",out[out[:,1].argmax(),0].round(3))
if os.environ.get('SAVE'): np.save(os.environ['SAVE'], np.array([x,h,q/h]))
