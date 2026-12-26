"""Compare sinusoidal spatial projections of one rod simulation."""
import render as v
from render import label,rect,rule,ink,dim,bg,grid,pos,neg,line,t,C,Image,ImageDraw,out,np,root
img=Image.new("RGB",(1920,1080),bg)
v.draw=ImageDraw.Draw(img)
label(68,67,'Three spatial patterns, one dominant late frequency',54,ink,'b')
label(70,132,'Each row tracks how strongly the charge distribution matches a sine wave along the rod. The vertical scales differ.',28,dim)
for x,title in [(276,'Spatial pattern'),(833,'First 45 ns'),(1535,'Last 45 ns')]:
 label(x,215,title,33,ink,'s','mm')
def curve(x0,x1,y,z,c):
 a=np.linspace(x0,x1,len(z))
 v.draw.line(list(zip(a.tolist(),(y-76*z).tolist())),c,5,joint='curve')
def ticks(x0,x1,y,titles):
 for x,title in zip(np.linspace(x0,x1,len(titles)),titles):
  rule(x,y-76,x,y+76,grid,2)
  if title: label(x,y+117,title,23,dim,'s','mm')
 rule(x0,y,x1,y,'#587189',2)
for j,(n,color,lim1,lim2) in enumerate([(1,pos,2.2,.13),(3,neg,.32,.024),(5,line,.36,.018)]):
 y=365+222*j
 rect(55,y-104,1865,y+104)
 label(83,y,'n = '+str(n),27,color,'b')
 ticks(200,438,y,['−0.75','0','+0.75 m'] if j==2 else ['']*3)
 curve(200,438,y,np.sin(np.pi*n*np.linspace(-.5,.5,401)),color)
 for start,lim,x in [(0,lim1,576),(45,lim2,1277)]:
  ticks(x,x+535,y,[str(k)+(' ns' if k==start+45 else '') for k in range(start,start+46,15)] if j==2 else ['']*4)
  for sign in (1,-1):
   label(x-13,y-sign*76,('+' if sign>0 else '−')+str(lim),23,dim,'s','rm')
  ind=(t>=start)&(t<=start+45)
  curve(x,x+535,y,C[ind,j]/lim,color)
label(68,995,'Left    sin(nπz/L)  with  L = 1.50 m',25,dim,'s')
label(68,1040,'Traces    Signed Fourier coefficients in pC/m from 50 equal segments. The two end segments include the end caps.',25,dim)
label(1845,993,'All three late traces repeat about every 11.3 ns.',29,ink,'s','rm')
img.save(out/'rod-fourier.png')
img.resize((1152,648),Image.Resampling.LANCZOS).save(root/'test-plot.png')
