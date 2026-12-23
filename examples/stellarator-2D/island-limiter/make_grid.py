"""2D grid for a model 5/5 magnetic island, symmetric along the O-point line.

    python3 make_grid.py nx ny rho_limiter out.nc [drift]     (nx without guard cells)

x = island helical flux H [T m^2], y = angle about the O-point, z = angle along
the O-point line (nz = 1). The limiter (both target faces) is at angle 0, the
outward side; surfaces inside radius rho_limiter are closed. The grid covers
12-97% of the island radius: the small hole at the O-point replaces boundary
conditions across the axis, and the separatrix itself is singular.

Also writes the plasma sources (0.3 MW, half to ions and half to electrons, and
2e20 ions/s), over the core-facing half of the outer boundary, and a zero
curvature vector.

drift (default 1) multiplies the strength of the ExB drift: g23 is multiplied and
g_23 divided by it, which leaves everything except the drift unchanged.

The angle is not orthogonal to the flux surfaces. The g12 metric term is
neglected (g12 = 0), because the anomalous diffusion operator does not have it.
"""
import sys, numpy as np, netCDF4 as nc
nx,ny,rl,out=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),sys.argv[4]
drift=float(sys.argv[5]) if len(sys.argv)>5 else 1.0
R0,rs,Bt,W2=5.5,0.5,2.5,0.05; m=5; Th=1e-3
xm=Bt*rs*W2; s=Th*R0/rs/xm; d=s*xm**2/4
r0,r1=0.12,0.97; NX=nx+4
rho_e=np.linspace(r0,r1,nx+1); rho=np.concatenate([[0,0],.5*(rho_e[1:]+rho_e[:-1]),[0,0]])
rho[:2]=rho[2]; rho[-2:]=rho[-3]
dH=2*d*np.diff(rho_e**2); dx=np.concatenate([[dH[0]]*2,dH,[dH[-1]]*2])
# y in (0,2pi), packed to the targets at both ends (target spacing 0.25 of average)
nf=40; ye=np.linspace(0,2*np.pi,ny*nf+1); th=ye-0.75*np.sin(ye)
def contour(r,th):
    lo=np.zeros_like(th); hi=np.full_like(th,1.0)
    c,si=np.cos(th),np.sin(th)
    f=lambda q:(s*(xm*q*c)**2/2+d*(1-np.cos(np.pi*q*si)))-2*d*r**2
    hi=np.where(f(hi)<0,1.5,hi)
    for _ in range(60):
        mid=.5*(lo+hi); g=f(mid)>0; hi=np.where(g,mid,hi); lo=np.where(g,lo,mid)
    q=.5*(lo+hi); return q*c, q*si
V={k:np.zeros((NX,ny)) for k in "J g11 g22 g33 g12 g13 g23 g_11 g_22 g_33 g_12 g_13 g_23 Bxy hthe Bpxy Rxy Zxy".split()}
dy=2*np.pi/ny
for i in range(NX):
    u,v=contour(rho[i],th); X=u*W2; Y=v*np.pi/m*rs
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
vc=2*np.pi*V['J']*dx[:,None]*dy; yc=.5*(ye[1:]+ye[:-1]).reshape(ny,nf).mean(1); tc=th[:-1].reshape(ny,nf).mean(1)
shape=np.exp(-((r1-rho[:,None])/0.06)**2)*np.where(np.cos(tc)<0,np.cos(tc)**2,0)[None,:]; shape[:2]=0;shape[-2:]=0
shape/= (shape*vc)[2:-2].sum(); P,S=0.3e6,2e20
for k,q in {'Nd+_src':S,'Pd+_src':P/2*2/3,'Pe_src':P/2*2/3}.items(): D.createVariable(k,'f8',('x','y'))[:]=q*shape
for k in ('bxcvx','bxcvy','bxcvz'): D.createVariable(k,'f8',('x','y'))[:]=0.
D.createVariable('rho','f8',('x',))[:]=rho; D.close()
L=(V['J']*V['Bxy']).sum(1)*dy
vol=2*np.pi*(V['J']*dx[:,None]*dy)[2:-2]
print("ixsep",ix,"circuit length m",L[[2,ix,-3]].round(0),"volume m3",vol.sum().round(2),"outer 2 cells, half:",vol[-2:,ny//4:3*ny//4].sum().round(4))
