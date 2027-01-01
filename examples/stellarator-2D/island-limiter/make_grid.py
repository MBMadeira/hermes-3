"""2D grid for a model W7-X divertor island, symmetric along the O-point line.

    python3 make_grid.py nx ny out.nc [--config model|low|standard|high]
                         [--drift f] [--no-sources] [--limiter rho]
                         [--target plate|radial|shadow|traced] [--tilt t]
                         [--shadow-length 40] [--shadow-map table.txt] [--D D0 D1] [--chi c0 c1] [--steepness 1]

nx, ny: cells without guards. x = island helical flux H [T m^2], y = angle about
the O-point, z = angle along the O-point line. Surfaces inside radius rho
(--limiter) are closed.

--target plate (default for low, standard and high): a flat plate across the wall
side of the island, at rho times the half width from the O-point. Each open surface
ends where it meets the plate, on the two sides of the O-point, and there is no
plasma behind it. With --tilt the plate is at rho + t v, where v is the poloidal
distance from the O-point over the distance from O-point to X-point (-1 to 1): the
two ends of the field lines are then not symmetric. rho may be negative (plate
between the O-point and the core). --target shadow: no wall. All surfaces are
closed, and behind the line rho + t v there is a loss with the rate of field lines
of --shadow-length [m] (component target_shadow). That stands for the real targets,
separate modules that shadow each other. --target traced (standard): the shadow of the real
targets and the length of the field lines in it, from field line tracing, averaged along the island
(--shadow-map, by default helium-beam/shadow_mean.txt, made by target_view.py there). The
island is then 4.0 cm wide (half width, average over the toroidal angle for diffusion) with
circuits as long as traced.
--D, --chi: values at the O-point and at the separatrix [m^2/s]. They rise with the flux to the power
--steepness in between (--steepness-chi: another one for chi). --wall-D, --wall-chi: other values on the wall side beyond 0.4 of the
radius, where the shadow of the targets is. --target radial (default for model): a thin plate from rho
outwards at angle 0, with a target face on each side.

The grid covers 12-97% of the island radius: the small hole at the O-point replaces
boundary conditions across the axis, and the separatrix itself is singular.

--edge R: outer radius, if not 0.97. Cells get narrower towards it. --xpoint R: beyond the separatrix, to R times the radius of the island. There the lines
H = const pass the island on either side, from one X-point to the next. y then starts at an X-point: first half on the side of the core, second half on the side
of the wall. --finest: width of the cells at the separatrix, over the radius of the island. --outside-map: targets there, from helium-beam/outside_view.py.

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
import argparse, os
import numpy as np, netCDF4 as nc
from scipy.interpolate import RegularGridInterpolator
from scipy.special import ellipk, ellipkinc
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
         'standard':dict(m=5,W2=0.037,Th=None,mean=2.4e-3,rl=0.35,rs=0.65), 'traced':dict(m=5,W2=0.0402,Th=None,mean=2.4e-3,rl=0.35,rs=0.85,circuit=398.), 'high':dict(m=4,W2=0.025,Th=None,mean=4.6e-3,rl=0.35,rs=0.65)}
p=argparse.ArgumentParser(); p.add_argument('nx',type=int); p.add_argument('ny',type=int); p.add_argument('out')
p.add_argument('--config',default='model',choices=('model','low','standard','high')); p.add_argument('--drift',type=float,default=1.0)
p.add_argument('--no-sources',action='store_true'); p.add_argument('--limiter',type=float)
p.add_argument('--target',choices=('plate','radial','shadow','traced')); p.add_argument('--D',type=float,nargs=2); p.add_argument('--chi',type=float,nargs=2); p.add_argument('--nu',type=float,nargs=2); p.add_argument('--steepness',type=float,default=1.); p.add_argument('--steepness-chi',type=float); p.add_argument('--wall-D',type=float); p.add_argument('--wall-chi',type=float); p.add_argument('--shadow-length',type=float,default=40.); p.add_argument('--shadow-map',default=os.path.join(os.path.dirname(os.path.abspath(__file__)),'helium-beam','shadow_mean.txt')); p.add_argument('--tilt',type=float,default=0.); p.add_argument('--hole',type=float,default=0.12); p.add_argument('--edge',type=float,default=0.97); p.add_argument('--xpoint',type=float); p.add_argument('--finest',type=float,default=0.004); p.add_argument('--outside-map',default=os.path.join(os.path.dirname(os.path.abspath(__file__)),'helium-beam','shadow_outside.txt'))
o=p.parse_args(); nx,ny,out,drift=o.nx,o.ny,o.out,o.drift
c=CONFIGS['traced' if o.target=='traced' else o.config]; m,W2=c['m'],c['W2']; pos=o.limiter if o.limiter is not None else c['rl']; tilt=o.tilt
target=o.target or ('radial' if o.config=='model' else 'plate')
R0,rs,Bt=5.5,c['rs'],2.5
WALL_FROM=0.4  # --wall-D, --wall-chi: from this radius on, where the shadow of the real targets starts
xm=Bt*rs*W2
def strength(Th): s=Th*R0/rs/xm; return s, s*xm**2/4
Th=c['Th'] or 1e-3; s,d=strength(Th)
def contour(r,th):
    lo=np.zeros_like(th); hi=np.full_like(th,1.0)
    c,si=np.cos(th),np.sin(th)
    f=lambda q:(s*(xm*q*c)**2/2+d*(1-np.cos(np.pi*q*si)))-2*d*r**2
    hi=np.where(f(hi)<0,1.5,hi)
    for _ in range(60):
        mid=.5*(lo+hi); g=f(mid)>0; hi=np.where(g,mid,hi); lo=np.where(g,lo,mid)
    q=.5*(lo+hi); return q*c, q*si
# Innermost surface that meets the plate: rho^2 = u^2 + (1 - cos(pi v))/2 on u = pos + tilt v
if target!='radial':
    vl=np.linspace(-1,1,20001); ul=pos+tilt*vl; r2=ul**2+(1-np.cos(np.pi*vl))/2; it=np.argmin(r2)
    rl=np.sqrt(r2[it]); th_l=np.arctan2(vl[it],ul[it])  # Its radius, and the angle of the point where it touches
else: rl,th_l=pos,0.
closed=target in ('shadow','traced')
if closed: rl,th_l=2.,0.  # All closed
front=target!='plate' or pos>0  # The O-point is in front of the plate
r1=o.edge; xpoint=o.xpoint is not None; r0=o.hole if front else max(o.hole,rl+0.02); NX=nx+4
rho_e=np.linspace(r0,r1,nx+1)
if xpoint or r1>0.97:  # Cells get narrower towards the separatrix, by the same factor from cell to cell
    def faces(n,width,last):  # n cells over width, the last one `last` wide, none wider than the uniform ones before
        lo,hi=1.,3.
        for _ in range(60):
            g=.5*(lo+hi); w=np.minimum(last*g**np.arange(n),WIDE); lo,hi=(g,hi) if w.sum()<width else (lo,g)
        return np.concatenate([[0],np.cumsum(w*width/w.sum())])
    WIDE=0.03; end=1. if xpoint else r1; nout=max(6,nx//5) if xpoint else 0; nin=nx-nout
    rho_e=end-faces(nin,end-r0,o.finest)[::-1]
    if xpoint: WIDE=0.06; rho_e=np.concatenate([rho_e,1+faces(nout,o.xpoint-1,o.finest)[1:]])
rho=np.concatenate([[0,0],.5*(rho_e[1:]+rho_e[:-1]),[0,0]])
rho[:2]=rho[2]; rho[-2:]=rho[-3]
dH=2*d*np.diff(rho_e**2); dx=np.concatenate([[dH[0]]*2,dH,[dH[-1]]*2])
# y in (0,2pi), packed to the targets at both ends (target spacing 0.25 of average)
nf=400 if xpoint or r1>0.97 else 40; ye=np.linspace(0,2*np.pi,ny*nf+1); th=ye if closed else ye-0.75*np.sin(ye)
if xpoint: assert closed; th=ye+np.pi/2  # Starts at an X-point: first the core-facing half, then the wall-facing half
def ends(r):  # Angles where surface r leaves the plate and meets it again
    if target=='radial' or r<=rl: return th_l,th_l+2*np.pi
    behind=lambda t: (lambda uv: uv[0]-pos-tilt*uv[1])(contour(r,np.atleast_1d(t)))
    def cross(a,b):  # behind(a) > 0 > behind(b)
        for _ in range(50):
            mid=.5*(a+b); a,b=(mid,b) if behind(mid)[0]>0 else (a,mid)
        return .5*(a+b)
    # From a point behind the plate, go round both ways to the first point in front
    t=np.linspace(0,2*np.pi,2001)+th_l+(0 if front else np.pi); q=behind(t); n0=int(np.argmax(q)); t0=t[n0]
    g=np.linspace(0,2*np.pi,2001); up=behind(t0+g); dn=behind(t0-g); a=int(np.argmax(up<0)); b=int(np.argmax(dn<0))
    return cross(t0+g[a-1],t0+g[a]), cross(t0-g[b-1],t0-g[b])+2*np.pi
def surface(r,t):  # u, v. Outside the separatrix: at the same v as the separatrix has at the angle t
    if r<1: return contour(r,t)
    _,v=contour(1.,t); return np.sign(np.cos(t))*np.sqrt(np.maximum(r**2-np.sin(np.pi*v/2)**2,0)),v
def angles(r):
    if xpoint: return th
    a,b=ends(r); return a+(b-a)*th/(2*np.pi)  # Of the cell faces
if c['Th'] is None:  # The pitch scales with Th: set the circuit average, or the circuit length at the O-point
    u,v=contour(0.73,th); dl=np.hypot(np.diff(u*W2),np.diff(v*np.pi/m*rs)); um,vm=.5*(u[1:]+u[:-1]),.5*(v[1:]+v[:-1])
    pitch=np.hypot(s*xm*um*Bt*rs, m*d*np.sin(np.pi*vm)/rs)/R0/Bt
    Th*=c['mean']/(dl.sum()/(dl/pitch).sum())
    if 'circuit' in c:  # small ellipse: 2 pi / sqrt(H_uu H_vv) in the units above
        u,v=contour(0.05,th); X_=u*W2; Y_=v*np.pi/m*rs; dl=np.hypot(np.diff(X_),np.diff(Y_)); um,vm=.5*(u[1:]+u[:-1]),.5*(v[1:]+v[:-1])
        Th=1e-3*(dl/(np.hypot(s*xm*um*Bt*rs, m*d*np.sin(np.pi*vm)/rs)/R0/Bt)).sum()/c['circuit']
    s,d=strength(Th); dH*=Th/1e-3; dx*=Th/1e-3
V={k:np.zeros((NX,ny)) for k in "J g11 g22 g33 g12 g13 g23 g_11 g_22 g_33 g_12 g_13 g_23 Bxy hthe Bpxy Rxy Zxy".split()}
dy=2*np.pi/ny; SH=np.zeros((NX,ny)); LI=np.zeros((NX,ny)); PA=np.zeros((NX,ny))
if target=='traced':  # From helium-beam/target_view.py: the part of the lines that is in the shadow, and their 1/L
    t_=np.loadtxt(o.shadow_map); nr_=len(np.unique(t_[:,0])); t_=t_.reshape(nr_,-1,5); t_=np.concatenate([t_,t_[:,:1]],1); t_[:,-1,1]=1
    MAP=[RegularGridInterpolator((t_[:,0,0],t_[0,:,1]),t_[:,:,q]) for q in (2,3)]
if xpoint and target=='traced':  # From helium-beam/outside_view.py
    q_=np.loadtxt(o.outside_map); nr_=len(np.unique(q_[:,0])); q_=q_.reshape(nr_,-1,4); rmax_=q_[-1,0,0]
    OUT=[RegularGridInterpolator((q_[:,0,0],q_[0,:,1]),q_[:,:,k],bounds_error=False,fill_value=None) for k in (2,3)]
TH=np.array([angles(r) for r in rho])
for i in range(NX):
    u,v=surface(rho[i],TH[i]); X=u*W2; Y=v*np.pi/m*rs
    dl=np.hypot(np.diff(X),np.diff(Y)); um,vm=.5*(u[1:]+u[:-1]),.5*(v[1:]+v[:-1])
    if rho[i]>1:  # The two halves are separate: no piece of line from one to the other at the X-points
        k=nf*ny//2; um[k]=um[k+1]; vm[k]=vm[k+1]; dl[k]=dl[k+1]; um[0]=um[1]; vm[0]=vm[1]; dl[0]=dl[1]; um[-1]=um[-2]; vm[-1]=vm[-2]; dl[-1]=dl[-2]; um[k-1]=um[k-2]; vm[k-1]=vm[k-2]; dl[k-1]=dl[k-2]
    gH=np.hypot(s*xm*um*Bt*rs, m*d*np.sin(np.pi*vm)/rs); Bp=gH/R0
    S=lambda q:q.reshape(ny,nf).sum(1)
    J=S(dl/Bp)/dy; h=S(dl)/dy; Bpm=h/J; B=np.hypot(Bt,Bpm)
    g11=S(gH**2*dl/Bp)/dy/J
    V['J'][i]=J; V['g11'][i]=g11; V['g_11'][i]=1/g11; V['g22'][i]=1/h**2; V['g_22'][i]=(J*B)**2
    V['g33'][i]=B**2/(R0*Bpm)**2; V['g_33'][i]=R0**2; V['g23'][i]=-Bt/(h*Bpm*R0); V['g_23'][i]=Bt*h*R0/Bpm
    if target=='traced' and rho[i]>1:  # Lines outside of the separatrix, on the wall side
        w_=dl/Bp*(um>0); f_=OUT[0](np.c_[np.full(len(vm),min(rho[i],rmax_)),vm]); g_=OUT[1](np.c_[np.full(len(vm),min(rho[i],rmax_)),vm])
        PA[i]=S(f_*w_)/S(dl/Bp); SH[i]=S(f_*g_*w_)/S(dl/Bp); LI[i]=np.where(PA[i]>0,SH[i]/np.maximum(PA[i],1e-30),0)
    elif target=='traced':
        k2=rho[i]**2; al=ellipkinc(np.unwrap(np.arctan2(np.sin(np.pi*vm/2),-um)),k2)/4/ellipk(k2)%1
        at_=np.c_[np.full(len(al),np.clip(rho[i],t_[0,0,0],t_[-1,0,0])),al]; w_=dl/Bp; f_=MAP[0](at_); PA[i]=S(f_*w_)/S(w_); SH[i]=S(f_*MAP[1](at_)*w_)/S(w_); LI[i]=SH[i]/np.maximum(PA[i],1e-30)
    if target=='shadow':  # 1/L, averaged over the volume of each cell. The edge of the shadow is 0.06 wide
        step=lambda q: .5*(1+np.tanh(q/0.03))
        SH[i]=S(step(um-pos-tilt*vm)/o.shadow_length*dl/Bp)/S(dl/Bp)
    V['Bxy'][i]=B; V['hthe'][i]=h; V['Bpxy'][i]=Bpm; V['Rxy'][i]=R0+X.reshape(-1)[nf//2:-1:nf]; V['Zxy'][i]=Y.reshape(-1)[nf//2:-1:nf]
V['g23']*=drift; V['g_23']/=drift
ix=NX if closed else 2+int(np.argmin(abs(rho_e-rl))) if rl>r0+0.5*(rho_e[1]-rho_e[0]) else 0  # 0: no closed surfaces
D=nc.Dataset(out,'w'); D.createDimension('x',NX); D.createDimension('y',ny)
for k,v in dict(nx=NX,ny=ny,ixseps1=ix,ixseps2=ix,jyseps1_1=-1,jyseps2_1=ny//2-1,jyseps1_2=ny//2-1,jyseps2_2=ny-1,ny_inner=ny//2,y_boundary_guards=0).items():
    D.createVariable(k,'i4')[...]=v
for k,v in V.items(): D.createVariable(k,'f8',('x','y'))[:]=v
D.createVariable('dx','f8',('x','y'))[:]=dx[:,None]*np.ones(ny); D.createVariable('dy','f8',('x','y'))[:]=dy
vc=2*np.pi*V['J']*dx[:,None]*dy; yc=.5*(ye[1:]+ye[:-1]).reshape(ny,nf).mean(1); tc=TH[:,:-1].reshape(NX,ny,nf).mean(2)
shape=np.exp(-((r1-rho[:,None])/0.06)**2)*np.where(np.cos(tc)<0,np.cos(tc)**2,0); shape[:2]=0;shape[-2:]=0
shape/= (shape*vc)[2:-2].sum(); P,S=(0,0) if o.no_sources else (0.3e6,2e20)
for k,q in {'Nd+_src':S,'Pd+_src':P/2*2/3,'Pe_src':P/2*2/3}.items(): D.createVariable(k,'f8',('x','y'))[:]=q*shape
pump=np.zeros((NX,ny)); pump[-3]=1  # Last cells: neutrals can leave the island (recycling component, neutral_pump)
if closed: D.createVariable('shadow_inv_length','f8',('x','y'))[:]=SH
if target=='traced': D.createVariable('shadow_line_inv_length','f8',('x','y'))[:]=LI; D.createVariable('shadow_part','f8',('x','y'))[:]=PA
for k,q in (('D',o.D),('chi',o.chi),('nu',o.nu or o.D)):  # [m^2/s] at the O-point and at the separatrix, with the flux to the power --steepness between
    if q:
        q_=np.repeat((q[0]+(q[1]-q[0])*np.minimum(rho,1)**(2*(o.steepness_chi if k=='chi' and o.steepness_chi else o.steepness)))[:,None],ny,1); w_={'D':o.wall_D,'chi':o.wall_chi,'nu':o.wall_D}[k]
        if w_ is not None: q_[(rho[:,None]>WALL_FROM)&(np.cos(tc)>0)]=w_
        for sp in ('d+','e') if k!='nu' else ('d+',): D.createVariable(k+'_'+sp,'f8',('x','y'))[:]=q_
D.createVariable('is_pump','f8',('x','y'))[:]=pump
for k in ('bxcvx','bxcvy','bxcvz'): D.createVariable(k,'f8',('x','y'))[:]=0.
nu=V['g_23']*drift/R0**2  # dz/dy along the field
z0=np.zeros((NX,ny)); z0[:,1:]=np.cumsum(.5*(nu[:,1:]+nu[:,:-1])*dy,1); D.createVariable('zShift','f8',('x','y'))[:]=z0+.5*nu[:,:1]*dy
D.createVariable('ShiftAngle','f8',('x',))[:]=nu.sum(1)*dy
D.createVariable('rho','f8',('x',))[:]=rho
for k,v in (('theta_target',TH[:,0]),('theta_end',TH[:,-1])): D.createVariable(k,'f8',('x',))[:]=v  # Angles of the target on each surface
D.createVariable('xpoint','i4')[...]=int(xpoint)  # 1: y starts at an X-point, 90 degrees from the middle of the wall side
if xpoint: D.createVariable('ix_separatrix','i4')[...]=2+int(np.sum(.5*(rho_e[1:]+rho_e[:-1])<1))  # First index outside, for mesh:type = island
D.close()
L=(V['J']*V['Bxy']).sum(1)*dy
vol=2*np.pi*(V['J']*dx[:,None]*dy)[2:-2]
print(o.config,"largest pitch %.2e"%Th,"ixsep",ix,"circuit length m",L[[2,min(ix,NX-3),NX//2,-3]].round(0),"volume m3",vol.sum().round(2),"outer 2 cells, half:",vol[-2:,ny//4:3*ny//4].sum().round(4))
