"""2D grid for a model W7-X divertor island, symmetric along the O-point line.

    python3 make_grid.py nx ny out.nc [--config model|low|standard|high]
                         [--drift f] [--no-sources] [--limiter rho]
                         [--target plate|radial]

nx, ny: cells without guards. x = island helical flux H [T m^2], y = angle about
the O-point, z = angle along the O-point line. Surfaces inside radius rho
(--limiter) are closed.

--target plate (default for low, standard and high): a flat plate across the wall
side of the island, at rho times the half width from the O-point. Each open surface
ends where it meets the plate, on the two sides of the O-point, and there is no
plasma behind it. --target radial (default for model): a thin plate from rho
outwards at angle 0, with a target face on each side.

The grid covers 12-97% of the island radius: the small hole at the O-point replaces
boundary conditions across the axis, and the separatrix itself is singular.

--config sets the poloidal mode number m, the half width of the island [m], the
largest field line pitch and the closed fraction of the radius (see CONFIGS).
"model" is the island of the first tests: 5/5, wide, with the pitch of low iota.

--drift multiplies the strength of the ExB drift: g23 is multiplied and g_23
divided by it, which leaves everything except the drift unchanged.

Writes plasma sources (0.3 MW, half to ions and half to electrons, and 2e20
ions/s) over the core-facing half of the outer boundary, unless --no-sources: use
that with density and temperature set at the outer boundary. Also writes a zero
curvature vector, and the zShift and ShiftAngle needed for 3D (nz > 1) runs.

The angle is not orthogonal to the flux surfaces. The g12 metric term is
neglected (g12 = 0), because the anomalous diffusion operator does not have it.
"""
import argparse
import numpy as np, netCDF4 as nc
# m: islands around the poloidal circumference. W2: half width. Th: largest pitch,
# chosen so that the circuit average at 73% radius is that of field line tracing in
# the vacuum field, 1.04e-3 (low iota) and 2.4e-3 (standard), and for high iota
# 1.9 times standard, the ratio of the EMC3-Eirene values 0.0073 and 0.0038 [1].
# rs: effective minor radius, larger than the real one so that the length of an
# island circuit is close to the traced one (low iota 711 m, standard 530 m).
# Widths and closed fractions are read off published Poincare plots [2, 3]; the
# high iota ones are the least certain.
# [1] DPG/EPS 2026 poster 2.065, https://plan.events.mpg.de/event/187/contributions/2682/
# [2] Hammond et al. PPCF 61 (2019) 125001  [3] Flom et al. arXiv:2312.01240
CONFIGS={'model':dict(m=5,W2=0.05,Th=1.0e-3,rl=0.6,rs=0.5), 'low':dict(m=6,W2=0.045,Th=None,mean=1.04e-3,rl=0.35,rs=0.65),
         'standard':dict(m=5,W2=0.037,Th=None,mean=2.4e-3,rl=0.35,rs=0.65), 'high':dict(m=4,W2=0.025,Th=None,mean=4.6e-3,rl=0.35,rs=0.65)}
p=argparse.ArgumentParser(); p.add_argument('nx',type=int); p.add_argument('ny',type=int); p.add_argument('out')
p.add_argument('--config',default='model',choices=CONFIGS); p.add_argument('--drift',type=float,default=1.0)
p.add_argument('--no-sources',action='store_true'); p.add_argument('--limiter',type=float)
p.add_argument('--target',choices=('plate','radial'))
o=p.parse_args(); nx,ny,out,drift=o.nx,o.ny,o.out,o.drift
c=CONFIGS[o.config]; m,W2=c['m'],c['W2']; rl=o.limiter if o.limiter else c['rl']
target=o.target or ('radial' if o.config=='model' else 'plate')
R0,rs,Bt=5.5,c['rs'],2.5
xm=Bt*rs*W2
def strength(Th): s=Th*R0/rs/xm; return s, s*xm**2/4
Th=c['Th'] or 1e-3; s,d=strength(Th)
r0,r1=0.12,0.97; NX=nx+4
rho_e=np.linspace(r0,r1,nx+1); rho=np.concatenate([[0,0],.5*(rho_e[1:]+rho_e[:-1]),[0,0]])
rho[:2]=rho[2]; rho[-2:]=rho[-3]
dH=2*d*np.diff(rho_e**2); dx=np.concatenate([[dH[0]]*2,dH,[dH[-1]]*2])
# y in (0,2pi), packed to the targets at both ends (target spacing 0.25 of average)
nf=40; ye=np.linspace(0,2*np.pi,ny*nf+1); th=ye-0.75*np.sin(ye)
def theta_target(r):  # Angle at which surface r meets the plate (0: does not)
    if target=='radial' or r<=rl: return 0.
    lo,hi=0.,np.pi/2
    for _ in range(50):
        mid=.5*(lo+hi); lo,hi=(mid,hi) if contour(r,np.array([mid]))[0][0]>rl else (lo,mid)
    return .5*(lo+hi)
def angles(r): t=theta_target(r); return t+(1-t/np.pi)*th  # Of the cell faces
def contour(r,th):
    lo=np.zeros_like(th); hi=np.full_like(th,1.0)
    c,si=np.cos(th),np.sin(th)
    f=lambda q:(s*(xm*q*c)**2/2+d*(1-np.cos(np.pi*q*si)))-2*d*r**2
    hi=np.where(f(hi)<0,1.5,hi)
    for _ in range(60):
        mid=.5*(lo+hi); g=f(mid)>0; hi=np.where(g,mid,hi); lo=np.where(g,lo,mid)
    q=.5*(lo+hi); return q*c, q*si
if c['Th'] is None:  # The pitch scales with Th: set the circuit average
    u,v=contour(0.73,th); dl=np.hypot(np.diff(u*W2),np.diff(v*np.pi/m*rs)); um,vm=.5*(u[1:]+u[:-1]),.5*(v[1:]+v[:-1])
    pitch=np.hypot(s*xm*um*Bt*rs, m*d*np.sin(np.pi*vm)/rs)/R0/Bt
    Th*=c['mean']/(dl.sum()/(dl/pitch).sum()); s,d=strength(Th); dH*=Th/1e-3; dx*=Th/1e-3
V={k:np.zeros((NX,ny)) for k in "J g11 g22 g33 g12 g13 g23 g_11 g_22 g_33 g_12 g_13 g_23 Bxy hthe Bpxy Rxy Zxy".split()}
dy=2*np.pi/ny
TH=np.array([angles(r) for r in rho])
for i in range(NX):
    u,v=contour(rho[i],TH[i]); X=u*W2; Y=v*np.pi/m*rs
    dl=np.hypot(np.diff(X),np.diff(Y)); um,vm=.5*(u[1:]+u[:-1]),.5*(v[1:]+v[:-1])
    gH=np.hypot(s*xm*um*Bt*rs, m*d*np.sin(np.pi*vm)/rs); Bp=gH/R0
    S=lambda q:q.reshape(ny,nf).sum(1)
    J=S(dl/Bp)/dy; h=S(dl)/dy; Bpm=h/J; B=np.hypot(Bt,Bpm)
    g11=S(gH**2*dl/Bp)/dy/J
    V['J'][i]=J; V['g11'][i]=g11; V['g_11'][i]=1/g11; V['g22'][i]=1/h**2; V['g_22'][i]=(J*B)**2
    V['g33'][i]=B**2/(R0*Bpm)**2; V['g_33'][i]=R0**2; V['g23'][i]=-Bt/(h*Bpm*R0); V['g_23'][i]=Bt*h*R0/Bpm
    V['Bxy'][i]=B; V['hthe'][i]=h; V['Bpxy'][i]=Bpm; V['Rxy'][i]=R0+X.reshape(-1)[nf//2:-1:nf]; V['Zxy'][i]=Y.reshape(-1)[nf//2:-1:nf]
V['g23']*=drift; V['g_23']/=drift
ix=2+int(np.argmin(abs(rho_e-rl)))
D=nc.Dataset(out,'w'); D.createDimension('x',NX); D.createDimension('y',ny)
for k,v in dict(nx=NX,ny=ny,ixseps1=ix,ixseps2=ix,jyseps1_1=-1,jyseps2_1=ny//2-1,jyseps1_2=ny//2-1,jyseps2_2=ny-1,ny_inner=ny//2,y_boundary_guards=0).items():
    D.createVariable(k,'i4')[...]=v
for k,v in V.items(): D.createVariable(k,'f8',('x','y'))[:]=v
D.createVariable('dx','f8',('x','y'))[:]=dx[:,None]*np.ones(ny); D.createVariable('dy','f8',('x','y'))[:]=dy
vc=2*np.pi*V['J']*dx[:,None]*dy; yc=.5*(ye[1:]+ye[:-1]).reshape(ny,nf).mean(1); tc=TH[:,:-1].reshape(NX,ny,nf).mean(2)
shape=np.exp(-((r1-rho[:,None])/0.06)**2)*np.where(np.cos(tc)<0,np.cos(tc)**2,0); shape[:2]=0;shape[-2:]=0
shape/= (shape*vc)[2:-2].sum(); P,S=(0,0) if o.no_sources else (0.3e6,2e20)
for k,q in {'Nd+_src':S,'Pd+_src':P/2*2/3,'Pe_src':P/2*2/3}.items(): D.createVariable(k,'f8',('x','y'))[:]=q*shape
for k in ('bxcvx','bxcvy','bxcvz'): D.createVariable(k,'f8',('x','y'))[:]=0.
nu=V['g_23']*drift/R0**2  # dz/dy along the field
z0=np.zeros((NX,ny)); z0[:,1:]=np.cumsum(.5*(nu[:,1:]+nu[:,:-1])*dy,1); D.createVariable('zShift','f8',('x','y'))[:]=z0+.5*nu[:,:1]*dy
D.createVariable('ShiftAngle','f8',('x',))[:]=nu.sum(1)*dy
D.createVariable('rho','f8',('x',))[:]=rho
D.createVariable('theta_target','f8',('x',))[:]=TH[:,0]; D.close()  # Angle of the target on each surface
L=(V['J']*V['Bxy']).sum(1)*dy
vol=2*np.pi*(V['J']*dx[:,None]*dy)[2:-2]
print(o.config,"largest pitch %.2e"%Th,"ixsep",ix,"circuit length m",L[[2,ix,NX//2,-3]].round(0),"volume m3",vol.sum().round(2),"outer 2 cells, half:",vol[-2:,ny//4:3*ny//4].sum().round(4))
