"""Helically averaged metric of a 5/5 magnetic island from field-line tracing.

Field:  B = grad(pt) x grad(th) + grad(ph) x grad(pp)     (divergence-free)
        pp = pt + H,  H(x,a) = s x^2/2 + d cos(5a),  x = pt - p0,  a = th - ph
H (the island flux per radian) is an exact invariant, so every quantity has a reference
value. The embedding (pt,th,ph) -> (R,Z) is deliberately not helically symmetric:
rotating ellipse, 1/R field, mirror term.

Bins of field-line integrals over N circuits of the island (N large), per bin of angle:
  V  = <int dl/B>/N                 -> J dy          (volume)
  K  = <int |grad H|^2 dl/B>/N      -> J g11 dy      (radial diffusion)
  P  = <int |grad H|^2/B^2 dl/B>/N  -> polarisation (vorticity) operator
  C  = <int B_zeta/B^2 B^ph dl/B>/N -> -J g11 g23/B^2 dy   (ExB)
  L  = <int dl>/N, M = <int B dl>/N -> transit length and conduction resistance
"""
import numpy as np
from scipy.integrate import solve_ivp
R0,rs,Bt,W2=5.5,0.5,2.5,0.05; m=5; Th=1e-3
EPS,MIR=0.25,0.04                      # ellipticity, mirror modulation of the minor radius
p0=Bt*rs**2/2; xm=Bt*rs*W2; s=Th*R0/rs/xm; d=s*xm**2/4
def pos(pt,th,ph):
    q=np.sqrt(2*pt/Bt); r=q*(1+q*np.cos(th)/(3*R0))*(1+MIR*np.cos(5*ph))
    return np.array([R0+r*(np.cos(th)+EPS*np.cos(th-5*ph)), r*(np.sin(th)-EPS*np.sin(th-5*ph))])
def geom(x,a,ph):
    pt=p0+x; th=a+ph; h=1e-5
    def D(i):
        e=[0,0,0]; e[i]=h; v=[pt,th,ph]
        return (pos(*[v[k]+e[k] for k in range(3)])-pos(*[v[k]-e[k] for k in range(3)]))/(2*h)
    R=pos(pt,th,ph)[0]; O=0*R
    ep,et,ef=D(0),D(1),D(2)
    # vectors as (R, toroidal, Z)
    ep=np.array([ep[0],O,ep[1]]); et=np.array([et[0],O,et[1]]); ef=np.array([ef[0],R,ef[1]])
    jac=np.einsum('i...,i...',ep,np.cross(et,ef,axis=0)); sg=np.sign(jac); jac=np.abs(jac)
    Ha=-m*d*np.sin(m*a); Hx=s*x
    B=(ef+(1+Hx)*et-Ha*ep)/jac; Bm=np.sqrt((B**2).sum(0))
    gp=np.cross(et,ef,axis=0)*sg/jac; gt=np.cross(ef,ep,axis=0)*sg/jac; gf=np.cross(ep,et,axis=0)*sg/jac
    g=Hx*gp+Ha*(gt-gf); g2=(g**2).sum(0)
    return dict(B=Bm,jac=jac,g2=g2,C=(B*(ef+et)).sum(0)/Bm**2)
def angle(x,a): return np.arctan2((a-np.pi/m)/(np.pi/m), x/xm)%(2*np.pi)
def rhs(t,y): return [m*d*np.sin(m*y[1]), s*y[0]]
def orbit(rho,T,n):
    x0=np.sqrt(2*(2*d*rho**2)/s); t=(np.arange(n)+.5)*T/n
    y=solve_ivp(rhs,(0,T),[x0,np.pi/m],method='DOP853',t_eval=t,rtol=1e-11,atol=1e-14).y
    return t,y[0],y[1]
def period(rho):
    ev=lambda t,y:y[1]-np.pi/m; ev.direction=1
    x0=np.sqrt(4*d*rho**2/s); r=solve_ivp(rhs,(0,2e4),[x0,np.pi/m],method='DOP853',events=ev,rtol=1e-11,atol=1e-14)
    return [t for t in r.t_events[0] if t>1][0]
def binsum(an,q,nb): return np.bincount((an/(2*np.pi)*nb).astype(int)%nb,q,nb)
def weights(G,dt):       # dl/B = jac dph
    j=G['jac']*dt; B=G['B']
    return dict(V=j,K=j*G['g2'],P=j*G['g2']/B**2,C=dt*G['C'],L=j*B,M=j*B*B)
def traced(rho,nb=32,N=40):
    T=period(rho); t,x,a=orbit(rho,N*T,int(N*T/(2*np.pi)*400)); G=geom(x,a,t); an=angle(x,a)
    return {k:binsum(an,w,nb)/N for k,w in weights(G,t[1]-t[0]).items()},T
def exact(rho,nb=32,nz=128):
    T=period(rho); t,x,a=orbit(rho,T,20000); an=angle(x,a); z=np.arange(nz)*2*np.pi/nz
    E={};sp={k:[] for k in('jac','g2','B')}
    for zz in z:
        G=geom(x,a,zz+0*x)
        for k in sp: sp[k].append(np.sqrt(G[k][::50]) if k=='g2' else G[k][::50])
        for k,w in weights(G,t[1]-t[0]).items(): E[k]=E.get(k,0)+binsum(an,w,nb)/nz
    sp={k:np.array(v) for k,v in sp.items()}
    return E,{k:((v.max(0)-v.min(0))/2/v.mean(0)).mean() for k,v in sp.items()}
if __name__=="__main__":
    for rho in(.3,.6,.9,.97):
        A,T=traced(rho); E,sp=exact(rho)
        print(f"rho {rho}: circuit {A['L'].sum():.0f} m, {T/2/np.pi:.1f} turns | half-range over zeta [%]",{k:round(100*v,1) for k,v in sp.items()})
        print("   max bin error [%]",{k:round(100*np.abs(A[k]/E[k]-1).max(),2) for k in A}, " one circuit only:",{k:round(100*np.abs(traced(rho,N=1)[0][k]/E[k]-1).max(),1) for k in('V','K')})
        Bb=A['L']/A['V']; print("   single-Bbar error in conduction [%]",round(100*np.abs(A['M']/(Bb*A['L'])-1).max(),2)," P vs K/B^2 [%]",round(100*np.abs(A['P']*Bb**2/A['K']-1).max(),2))
        C=A['C']/(T/ (2*np.pi)); CB=E['C']; # C per unit ph
        dph=binsum(angle(*orbit(rho,T,20000)[1:]),np.full(20000,T/20000),32)
        w=(E['C']/dph)*Bb; print("   w/phi' = C*B [m]: min,max",w.min().round(3),w.max().round(3))
        TH=np.sqrt(A['K']/A['V'])/(R0*Bb); print("   Theta[1e-3] at 0,45,90,135,180 deg",(1e3*TH[[0,4,8,12,16]]).round(3))
