// An axisymmetric initial-value Maxwell problem outside a very long PEC rod.
// Units: m, ns, pC. Run with node pulse.js [cells per radius] [period in m].
// u = 2*pi*epsilon0*r*E_r = -P_z in the notation of rod-decay.js.
// At the wall u is the line charge. Fourier transform along z to obtain
// u_tt/c^2 = r (u_r/r)_r - k^2 u. The wall has u_r=0 since E_z=0.
// Initial flux P = -Q/2 erf(z / (sqrt(2) s)), s^2=sigma^2+(r-a)^2.
// Thus u is a Gaussian with integral Q at each radius. B=0 initially.
// Periodize u for the transform. No tip is in the observed causal region.
'use strict';
const fs = require('node:fs');
const path = require('node:path');
const cells = Number(process.argv[2] || 4), period = Number(process.argv[3] || 96);
if (!Number.isInteger(cells) || cells < 1 || !Number.isInteger(period) || period < 96)
  throw Error('Use positive integer cells and an integer period of at least 96 m.');
const c=0.299792458, a=0.015, sigma=0.15, charge=1, duration=48;
const dr=a/cells, dt=0.04/cells, steps=duration*25*cells;
const factor=(c*dt/dr)**2;
const modes=1+Math.ceil(8.5*period/(2*Math.PI*sigma)); // < 3e-16 initial tail
const k2=Float64Array.from({length:modes},(_,j)=>(2*Math.PI*j/period)**2);
const axial=k2.map(v=>v*(c*dt)**2);
if (4*factor+axial.at(-1)>=4) throw Error('Unstable grid.');
// Only radii within "steps" radial stencil hops can reach the surface.
// The shrinking domain eliminates any artificial outer boundary reflection.
let u=new Float64Array((steps+1)*modes), prev=new Float64Array(u.length);
const left=new Float64Array(steps), right=new Float64Array(steps);
for (let i=0;i<=steps;i++){
  const radius=cells+i;
  const mass=Math.log((radius+.5)/(i===0?radius:radius-.5));
  if(i>0) left[i]=factor/((radius-.5)*mass);
  right[i]=factor/((radius+.5)*mass);
  const variance=sigma*sigma+(i*dr)**2;
  for(let j=0;j<modes;j++) u[i*modes+j]=charge*Math.exp(-.5*k2[j]*variance);
}
const frames=[];
for(let n=0;n<=steps;n++){
  if(n%cells===0) frames.push(Array.from(u.subarray(0,modes)));
  const scale=n===0?.5:1;
  for(let i=0;i<steps-n;i++){
    const l=left[i], r=right[i], base=i*modes, lower=i?base-modes:0;
    for(let j=0;j<modes;j++){
      const p=base+j, x=u[p];
      const inc=l*(u[lower+j]-x)+r*(u[p+modes]-x)-axial[j]*x;
      prev[p]=n===0?x+scale*inc:2*x-prev[p]+inc;
    }
  }
  [u,prev]=[prev,u];
}
const dir=path.join(__dirname,'..','tmp','ringdown');
fs.mkdirSync(dir,{recursive:true});
const file=path.join(dir,`pulse-${cells}-${period}.json`);
fs.writeFileSync(file,JSON.stringify({a,sigma,c,charge,period,dr,dt,sample_ns:.04,frames}));
console.log(file);
