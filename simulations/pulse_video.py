"""Render the 48 ns pulse experiment at fixed scales. Run pulse.js 6 first."""
import csv
import functools
import subprocess
import sys
import imageio_ffmpeg
import numpy as np
from PIL import Image, ImageDraw, ImageFont
from measure import cache, out, load_run, measure

cfg,t,z,rho=load_run(cache/'pulse-6-96.json',dz=.0025)
center,peak,left,right,width=measure(z,rho)
start=np.searchsorted(t,2.)
assert np.isfinite(width[start:]).all() and rho.max()<2.8 and rho.min()>-1e-9
assert peak[start:].max()<1.2 and np.all((width[start:]>.39)&(width[start:]<.415))
ink='#F3F8FE'; dim='#ACC3D7'; grid='#2A4256'; panel='#102335'; bg='#081724'
green='#51E2CC'; blue='#91BCFD'; yellow='#FFCF80'
@functools.lru_cache(None)
def font(s,w):
    name={'n':'segoeui','s':'seguisb','b':'segoeuib','m':'consolab'}[w]
    return ImageFont.truetype('C:/Windows/Fonts/'+name+'.ttf',s)

def text(x,y,label,size=24,color=ink,w='n',a='lm'):
    dr.text((x,y),label,fill=color,font=font(size,w),anchor=a)
def rule(x,y,x2,y2,color=grid,thick=2):
    dr.line((x,y,x2,y2),color,thick)
def dot(x,y,r,color):
    dr.ellipse((x-r,y-r,x+r,y+r),color)
def path(x,y,color,thick=4):
    dr.line(list(zip(x.tolist(),y.tolist())),color,thick,joint='curve')
def axes(x0,x1,y0,y1,xticks,yticks):
    for x,l in xticks:
        rule(x,y0,x,y1)
        text(x,y1+28,l,22,dim,'s','mm')
    for y,l in yticks:
        rule(x0,y,x1,y)
        text(x0-15,y,l,22,dim,'s','rm')
def xf(pos): return 976+52*pos
def yf(v): return 480-87*v
def xc(pos): return 549+540*pos
def yc(v): return 920-158*v
def xt(ns): return 1125+14.25*ns
def yw(w): return 920-7600*(w-.39)

base=Image.new('RGB',(1920,1080),bg)
dr=ImageDraw.Draw(base)
text(65,56,'A Gaussian charge pulse on a long rod',52,ink,'b')
text(68,119,'30 mm diameter    /    Perfect conductor in vacuum    /    +1 pC initially at rest    /    No end reflections',26,dim)
text(1851,42,'SIMULATED TIME',22,dim,'b','rm')
for box in [(54,164,1866,558),(54,580,1005,999),(1026,580,1866,999)]:
    dr.rounded_rectangle(box,22,fill=panel)
text(90,207,'Charge per unit length',32,ink,'s')
text(456,210,'pC/m',25,dim,'s')
text(1812,209,'Position along the rod',24,dim,'s','rm')
axes(xf(-16),xf(16),yf(2.8),yf(0),[(xf(x),str(x)+' m') for x in range(-16,17,4)],
     [(yf(y),'%g'%y) for y in (0,.7,1.4,2.1,2.8)])
rule(xf(0),yf(2.8),xf(0),yf(0),'#587189')
text(89,619,'Right-moving peak',32,ink,'s')
text(390,621,'pC/m',24,dim,'s')
text(1060,619,'Width at half maximum',31,ink,'s')
text(89,674,'Distance from peak',23,dim)
rule(415,675,453,675,green,5)
text(465,674,'Now',23)
rule(550,675,588,675,blue,4)
text(598,674,'At 2 ns',23)
rule(735,675,773,675,yellow,4)
text(785,674,'Half height',23)
text(1060,674,'Width in cm',23,dim)
text(1811,674,'Time in ns',23,dim,'n','rm')
axes(xc(-.75),xc(.75),yc(1.2),yc(0),[(xc(x),('%g'%x)+' m') for x in np.arange(-.75,.8,.25)],
     [(yc(y),'%g'%y) for y in (0,.3,.6,.9,1.2)])
axes(xt(0),xt(48),yw(.415),yw(.39),[(xt(x),str(x)) for x in range(0,49,8)],
     [(yw(y/100),'%g'%y) for y in np.arange(39,41.51,.5)])
text(65,1037,'All axes stay fixed. The close-up follows the peak from 2 ns, after the two pulses separate.',24,dim)
x=np.arange(-16.,16.001,.01)
local=np.arange(-.75,.7501,.0025)
reference=np.interp(center[start]+local,z,rho[start])
def frame(i):
    global dr
    image=base.copy()
    dr=ImageDraw.Draw(image)
    text(1853,105,'%.2f ns'%t[i],55,ink,'m','rm')
    text(1850,1037,'Launch in slow motion' if i<start else 'Peak position   %+.3f m'%center[i],25,dim,'s','rm')
    y=np.rint(yf(np.interp(abs(x),z,rho[i])))
    for sign,color,fill,sl in [(-1,blue,'#1E3957',slice(None,1601)),(1,green,'#12444B',slice(1600,None))]:
        if i==0: color,fill=green,'#12444B'
        xx=xf(x[sl])
        yy=y[sl]
        dr.polygon([(xx[0],yf(0)),*zip(xx.tolist(),yy.tolist()),(xx[-1],yf(0))],fill)
        path(xx,yy,color,4)
    if i<start:
        for x0,x1,txt in [(180,914,'Waiting for the two peaks to separate'),(1144,1789,'Measurements start at 2 ns')]:
            dr.rounded_rectangle((x0,785,x1,864),14,bg)
            text((x0+x1)/2,824,txt,26,dim,'s','mm')
    else:
        text(965,619,'%.3f pC/m'%peak[i],29,green,'m','rm')
        text(1822,619,'%.2f cm'%(width[i]*100),33,yellow,'m','rm')
        path(xc(local),yc(reference),blue,4)
        path(xc(local),yc(np.interp(abs(center[i]+local),z,rho[i])),green,5)
        lo,hi=xc(left[i]-center[i]),xc(right[i]-center[i])
        half=yc(.5*peak[i])
        rule(lo,half,hi,half,yellow,4)
        for a in (lo,hi): dot(a,half,6,yellow)
        if i>start: path(xt(t[start:i+1]),yw(width[start:i+1]),yellow,5)
        dot(xt(t[i]),yw(width[i]),7,yellow)
    return image

if __name__=='__main__':
    if '--preview' in sys.argv:
        for i in (0,50,550,1200):
            frame(i).resize((1152,648),Image.Resampling.LANCZOS).save(cache/f'pulse{i}.png')
        sys.exit()
    with open(out/'gaussian-pulse.csv','w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['time_ns','right_peak_z_m','right_peak_pC_per_m','half_height_left_m','half_height_right_m','fwhm_m'])
        for i,ns in enumerate(t):
            writer.writerow([round(ns,2)]+([round(a[i],9) for a in (center,peak,left,right,width)] if i>=start else ['']*5))
    cmd=[imageio_ffmpeg.get_ffmpeg_exe(),'-v','error','-y','-f','rawvideo','-s','1920x1080',
         '-pix_fmt','rgb24','-framerate','30','-i','pipe:0','-an','-c:v','libx264',
         '-preset','veryfast','-threads','5','-crf','16','-pix_fmt','yuv420p',
         '-movflags','+faststart',str(out/'gaussian-pulse.mp4')]
    with subprocess.Popen(cmd,stdin=subprocess.PIPE) as p:
        for i in range(len(t)):
            image=frame(i).tobytes()
            count=45 if i==0 else 60 if i==len(t)-1 else 4 if i<start else 1
            for _ in range(count): p.stdin.write(image)
        p.stdin.close()
        if p.wait(): raise RuntimeError('ffmpeg failed')
