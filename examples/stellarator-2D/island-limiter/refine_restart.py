"""Interpolate a single-processor restart file to a finer grid.

    python3 refine_restart.py coarse/BOUT.restart.0.nc fine/BOUT.restart.0.nc nx ny

nx, ny: size of the new grid without guard cells. The time is reset to 0.
"""
import sys,netCDF4 as nc,numpy as np
from scipy.ndimage import map_coordinates
a,b,nx,ny=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4])
A=nc.Dataset(a);B=nc.Dataset(b,'w')
s=[v.shape for v in A.variables.values() if v.ndim==3][0]; ox,oy=s[0]-4,s[1]-4
for n,dim in A.dimensions.items(): B.createDimension(n,(nx+4 if n=='x' else ny+4 if n=='y' else len(dim)))
B.setncatts({k:A.getncattr(k) for k in A.ncattrs()})
X=(np.arange(nx+4)-2+.5)*ox/nx-.5+2; Y=(np.arange(ny+4)-2+.5)*oy/ny-.5+2; G=np.meshgrid(X,Y,indexing='ij')
for k,v in A.variables.items():
    w=B.createVariable(k,v.dtype,v.dimensions); 
    for q in v.ncattrs():
        if q!='_FillValue': w.setncattr(q,v.getncattr(q))
    d=v[...]
    if v.dimensions[:2]==('x','y'):
        if d.ndim==3: d=np.stack([map_coordinates(d[...,z],G,order=1,mode='nearest') for z in range(d.shape[2])],-1)
        else: d=map_coordinates(d,G,order=1,mode='nearest')
    elif k in('nx','MXSUB'): d=np.array({'nx':nx+4,'MXSUB':nx}[k])
    elif k in('ny','MYSUB'): d=np.array(ny)
    elif k=='tt' : d=np.array(0.)
    w[...]=d
B.close()
