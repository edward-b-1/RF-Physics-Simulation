"""Reconstruct the surface charge and measure the right-moving pulse."""
from pathlib import Path
import json
import numpy as np

project=Path(__file__).resolve().parents[1]
cache=project/'tmp'/'ringdown'
out=project/'output'/'video'
out.mkdir(parents=True,exist_ok=True)

def load_run(file, dz=.005):
    conf=json.loads(file.read_bytes())
    modes=np.array(conf.pop('frames'))
    t=np.arange(len(modes))*conf['sample_ns']
    n=round(conf['period']/dz)
    assert n>2*modes.shape[1] and np.allclose(modes[:,0],conf['charge'],rtol=0,atol=1e-10)
    # Even in z. Invert a few rows at a time to avoid storing the whole period.
    z=np.arange(0,16.5+dz/2,dz)
    rho=np.empty((len(t),len(z)))
    for i in range(0,len(t),32):
        rho[i:i+32]=np.fft.irfft(modes[i:i+32],n=n,axis=1)[:,:len(z)]/dz
    assert np.max(abs(rho[0]-conf['charge']*np.exp(-.5*(z/conf['sigma'])**2)/
                      (np.sqrt(2*np.pi)*conf['sigma'])))<1e-10
    return conf,t,z,rho

def measure(z,rho):
    """Use the two nearest half-peak crossings. Ignore the overlapping launch."""
    dz=z[1]-z[0]
    rows=[]
    for y in rho:
        j=np.argmax(y)
        center=z[j]
        peak=y[j]
        if j:
            off=.5*(y[j-1]-y[j+1])/(y[j-1]-2*y[j]+y[j+1])
            center+=off*dz
            peak+=.25*(y[j+1]-y[j-1])*off
        left=np.flatnonzero(y[:j]<peak/2)
        right=np.flatnonzero(y[j:]<peak/2)
        if not left.size or not right.size:
            rows.append((center,peak,np.nan,np.nan,np.nan))
            continue
        def crossing(i):
            return z[i]+dz*(peak/2-y[i])/(y[i+1]-y[i])
        lo=crossing(left[-1])
        hi=crossing(j+right[0]-1)
        rows.append((center,peak,lo,hi,hi-lo))
    return np.array(rows).T

if __name__=='__main__':
    for file in sorted(cache.glob('pulse-*.json')):
        conf,t,z,rho=load_run(file)
        center,peak,lo,hi,width=measure(z,rho)
        print(file.name,'min/max',rho.min(),rho.max())
        for i in [0,25,50,75,100,125,250,500,750,1000,1200]:
            print('%.2f ns  %.6f m  %.6f pC/m  %.6f m  lag %.6f m   center density %.6f'%
                (t[i],center[i],peak[i],width[i],t[i]*conf['c']-center[i],rho[i,0]))
