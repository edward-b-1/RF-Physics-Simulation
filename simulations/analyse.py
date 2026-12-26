import json, numpy as np
from pathlib import Path
root=Path(__file__).resolve().parents[1]/'tmp'/'ringdown'
def data(name='fine'):
 d=json.loads((root/(name+'.json')).read_bytes())
 f=d['frames']
 t,Q,I,W=np.array([(a['t'],a['qAbove'][0],a['current'],a['stored_pJ']) for a in f]).T
 P=np.array([a['qAbove'][::2] for a in f])
 P[:,-1]=0
 rho=-np.diff(P,axis=1)/.03
 charges=np.column_stack((-rho[:,::-1],rho))
 z=np.arange(.015,.75,.03)
 C=rho@np.sin(np.outer(z,np.arange(1,14,2)*np.pi/1.5))*2/25
 return d,t,Q,I,W,charges,C

def fit(t,C,start,end,rank,k=3):
 x=C[(t>=start)&(t<=end)][::k,:6]
 H=np.lib.stride_tricks.sliding_window_view(x,80,axis=0).reshape(-1,80)
 U,S,Vh=np.linalg.svd(H,full_matrices=False)
 V=Vh[:rank].T
 p=np.log(np.linalg.eigvals(np.linalg.lstsq(V[:-1],V[1:],rcond=None)[0]).astype(complex))/(.06*k)
 A=np.linalg.lstsq(np.exp(np.outer(np.arange(len(x))*.06*k,p)),x,rcond=None)[0]
 return sorted([(w.imag*1000/(2*np.pi),-1/w.real,abs(a)*2) for w,a in zip(p,A) if w.imag>0 and w.imag<6])
if __name__=='__main__':
 for name in ['medium','check','fine']:
  if not (root/(name+'.json')).is_file() or not (root/(name+'.json')).stat().st_size: continue
  d,t,Q,I,W,R,C=data(name)
  print(name,d['maxBalanceError'],W[-1]/W[0],Q[-1],np.max(abs(I)))
  for start,end,rank in [(7,45,12),(9,45,18),(8,45,24),(12,45,16),(9,90,16)]:
   modes=fit(t,C,start,end,rank)
   print(start,end,rank,' '.join('%.3f/%.2f'%(f,tau) for f,tau,a in modes[:6]))
   if rank==18:
    for f,tau,a in modes[:4]: print(round(f,2),a.round(5))
  for i in range(0,int(t[-1]),5):
   b=(t>=i)&(t<=i+5)
   print(i, np.round([np.max(abs(R[b])),np.max(abs(Q[b])),np.max(abs(I[b])),W[b][0]/W[0]],6))
