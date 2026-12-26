"""Render a rod-decay.js run as a 1080p silent MP4 and export spatial samples."""
from analyse import data, root
from PIL import Image,ImageDraw,ImageFont
import numpy as np,subprocess,sys,csv,functools,imageio_ffmpeg
out=root.parents[1]/'output'/'video'
out.mkdir(exist_ok=True,parents=True)
preview='preview' in sys.argv
fixed='--fixed' in sys.argv
d,t,Q,I,W,R,C=data('check' if 'check' in sys.argv else 'fine')
fps=30
T=90
ink='#F3F8FE'; dim='#A8BED2'; grid='#283E52'; panel='#102335'; bg='#081724'
pos='#51E2CC'; neg='#FFA763'; line='#83BAFF'; yellow='#FFE499'
@functools.lru_cache(None)
def font(s,w):
 return ImageFont.truetype('C:/Windows/Fonts/'+{'s':'seguisb','n':'segoeui','b':'segoeuib','m':'consolab'}[w]+'.ttf',s)
def label(x,y,txt,size,c=ink,w='n',a='lm'):
 draw.text((x,y),txt,fill=c,font=font(size,w),anchor=a)
def rect(x,y,x1,y1,fill=panel,r=24):
 draw.rounded_rectangle((x,y,x1,y1),r,fill)
def rule(x,y,xx,yy,c=grid,width=2):
 draw.line((x,y,xx,yy),c,width)
def dot(x,y,r,c):
 draw.ellipse((x-r,y-r,x+r,y+r),c)
def num(x,n):
 if abs(x)<.5*10**(-n): x=0
 return (('%+.*f'%(n,x)) if x else ('%.*f'%(n,x))).replace('-','−')

base=Image.new('RGB',(1920,1080),bg)
draw=ImageDraw.Draw(base)
label(65,58,'Free oscillation of a conducting rod',54,ink,'b')
label(68,121,'1.50 m long   /   30 mm diameter   /   Perfect conductor in vacuum   /   No external drive',26,dim)
label(1852,44,'SIMULATED TIME',22,dim,'b','rm')
rect(54,173,1866,641)
label(92,220,'Charge per unit length',34,ink,'s')
label(486,222,'pC/m',26,dim,'s')
dot(760,222,8,pos)
label(781,220,'Positive',25,ink,'s')
dot(927,222,8,neg)
label(948,220,'Negative',25,ink,'s')
x0,x1=176,1776
mid=415
dh=144
for y in [mid-dh,mid-dh/2,mid+dh/2,mid+dh]:
 rule(x0,y,x1,y)
for j in range(7):
 x=x0+(x1-x0)*j/6
 rule(x,mid-dh,x,mid+dh,'#577387' if j==3 else grid)
 z=(j-3)*.25
 label(x,594, ('0' if not z else num(z,2))+' m',24,dim,'s','mm')
label(151,mid,'0',24,dim,'s','rm')
rule(x0,mid,x1,mid,'#6B869B',2)

rect(54,661,1321,1014)
label(92,707,'Net charge on the upper half',32,ink,'s')
label(555,709,'pC',25,dim,'s')
label(1276,709,'Fixed scale',24,dim,'s','rm')
X,Y=155,851
def tx(ns): return X+1116*ns/T
def ty(q): return Y-93*q
for i in range(0,91,10):
 x=tx(i)
 rule(x,Y-93,x,Y+93)
 label(x,975,str(i)+(' ns' if i==90 else ''),23,dim,'s','mm')
for q in [-1,0,1]:
 y=ty(q)
 rule(X,y,tx(T),y,'#55728C' if not q else grid)
 label(131,y,['−1','0','+1'][q+1],24,dim,'s','rm')
pts=list(zip(tx(t).tolist(),ty(Q).tolist()))
draw.line(pts,'#44617A',4,joint='curve')
rect(1341,661,1866,1014)
for y,name,unit in [(700,'Upper half charge','pC'),(810,'Current through center','mA'),(920,'Field energy nearby','%')]:
 label(1381,y,name,26,dim,'s')
 label(1822,y+48,unit,29,ink,'s','rm')
 if y<920: rule(1381,y+80,1822,y+80)
label(68,1045,'Each bar spans 3 cm. Positive current flows toward +z.',22,dim)
label(1851,1045,'Energy relative to the initial value inside a cylinder of radius 1.5 m and length 3 m.',22,dim,'n','rm')

def zoom(ns):
 if fixed: return 1
 # A 2 ns transition for each step in vertical magnification.
 g=1
 for time in [13,25,37,49,61,73,85]:
  s=np.clip((ns-time)/2,0,1)
  g*=1+s*s*(3-2*s)
 return g
def frame(i):
 global draw
 im=base.copy();draw=ImageDraw.Draw(im)
 ns=t[i]; g=zoom(ns); lim=4/g
 label(1853,107,'%.2f ns'%ns,56,ink,'m','rm')
 label(1818,220,'Fixed scale' if fixed else 'Vertical zoom   ×%g'%round(g,1),28,yellow,'s','rm')
 for sg in [-1,1]:
  label(151,mid-sg*dh,('+' if sg>0 else '−')+('%.3f'%lim).rstrip('0').rstrip('.'),24,dim,'s','rm')
 for j,v in enumerate(R[i]):
  x=x0+j*32
  y=mid-round(dh*v/lim)
  if mid!=y:
   draw.rectangle((x+2,min(y,mid),x+29,max(y,mid)),pos if v>0 else neg)
 x,y=pts[i]
 if i: draw.line(pts[:i+1],line,5,joint='curve')
 rule(x,Y-100,x,Y+100,yellow,2)
 dot(x,y,10,bg);dot(x,y,7,yellow)
 label(1380,749,num(Q[i],5),43,line,'m')
 label(1380,859,num(I[i],5),43,ink,'m')
 label(1380,969,('%.4f'%(100*W[i]/W[0])),43,ink,'m')
 return im
if __name__=='__main__':
 scaled=np.array([zoom(s) for s in t])*np.max(abs(R),axis=1)
 print('Maximum displayed value',scaled.max(),'at',t[scaled.argmax()],flush=True)
 if preview:
  for tp in (0,2.22,17,42,70,90):
   i=np.argmin(abs(t-tp))
   frame(i).resize((1152,648),Image.Resampling.LANCZOS).save(root/f'sample{tp}.png')
  sys.exit()
 assert scaled.max()<4.01 and t[-1]==T
 if not fixed:
  with open(out/'rod-ringdown.csv','w',newline='') as f:
   writer=csv.writer(f)
   writer.writerow(['time_ns','Q_upper_pC','I_center_mA','energy_in_cylinder_pJ','net_energy_out_pJ']+
    [f'sin_{n}_pC_per_m' for n in range(1,14,2)]+[f'lambda_z_{j:+04d}mm_pC_per_m' for j in range(-735,736,30)])
   for i,ns in enumerate(t):
    writer.writerow([ns,Q[i],I[i],round(W[i],12),round(d['frames'][i]['netOut_pJ'],12),*C[i].round(9),*R[i].round(9)])
 cmd=[imageio_ffmpeg.get_ffmpeg_exe(),'-loglevel','error','-y','-f','rawvideo','-s','1920x1080','-pix_fmt','rgb24','-framerate',str(fps),'-i','pipe:0','-an','-vcodec','libx264','-preset','veryfast','-threads','5','-crf','16','-pix_fmt','yuv420p','-movflags','+faststart',str(out/'rod-ringdown.mp4')]
 if fixed: cmd[-1]=str(out/'rod-ringdown-fixed.mp4')
 with subprocess.Popen(cmd,stdin=subprocess.PIPE) as p:
  for i in range(len(t)):
   if i%300==0: print(i,flush=True)
   raw=frame(i).tobytes()
   for _ in range(45 if i==0 else 60 if i==len(t)-1 else 1):
    p.stdin.write(raw)
  p.stdin.close()
  assert p.wait()==0
