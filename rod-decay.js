// Free electromagnetic decay of one continuous, initially neutral PEC cylinder.
// Run with Node.js: node rod-decay.js 2 > decay.json
// Arguments: cells per radius (1, 2, 3, ...), observation time (ns),
// initial field width (m), optional profile "linear" or "sine".
// No external packages. Cost grows roughly as (time * resolution)^3.
//
// Axisymmetric vacuum Maxwell equations in terms of a flux function P(r,z,t):
//   E_r = -P_z/(2 pi epsilon0 r), E_z = P_r/(2 pi epsilon0 r),
//   H_phi = P_t/(2 pi r).
// Then P_tt/c^2 = P_zz + r d_r(P_r/r). This automatically satisfies Gauss's
// law in vacuum. Put a reflecting (zero normal derivative) condition on the
// metal so tangential E vanishes. On the axis P=0. Use even symmetry in z.
// On the rod P(a,z) is the charge above z, INCLUDING the upper end cap,
// by integration of epsilon0 E_normal. The upward current is P_t(a,z).
// P in pC, lengths in m, time in ns, current in mA.
'use strict';
const [res='2', duration='30', extent='0.75', profile='linear'] = process.argv.slice(2);
const A=Number(res), width=Number(extent), end=Number(duration);
if(!Number.isInteger(A)||A<1||!(width>0)||!(end>0)||!['linear','sine'].includes(profile))
  throw Error('Use a positive integer mesh factor, positive duration and width, and linear or sine.');
const c=0.299792458, a=0.015, h=0.75, d=a/A, dt=0.03/A;
const J=50*A, R=A+Math.ceil(width/d), steps=Math.round(end/dt);
const s2=(c*dt/d)**2;
// Outside this box an artificial boundary cannot affect the measured rod:
// even numerical stencils travel at most one grid edge per step. We compute
// the intersection of the initial data's future and the observer's past.
const B=Math.max(2*J,R+1); // enclosing cylinder radius and half-length in cells
const stride=B+Math.ceil(steps/2)+4, rows=stride;
let p=new Float64Array(rows*stride), prev=new Float64Array(rows*stride);
const mass=i=>Math.log((i+.5)/(i-.5));
const side=Math.log((A+.5)/A);
const weights=[];
// Integrate (P_tt/c^2)/r = div(grad P/r) over a dual cell, excluding
// metal. Weights at the circular rim include the exposed 3/4 of the cell.
function coeff(i,down,up,left,right){
  const m=(down+up)/2;
  return [s2*left/((i-.5)*m),s2*right/((i+.5)*m),s2*down/m,s2*up/m];
}
for(let i=1;i<rows;i++)weights[i]=coeff(i,mass(i),mass(i),1,1);
const wall=coeff(A,side,side,0,1), rim=coeff(A,side,mass(A),.5,1);
// P_t=0 initially. A specified charge alone would leave the surrounding
// fields undetermined. Choose a compact field with P=F(r)G(z) outside
// the barrel and zero above the end. The step in E_r at z=h launches a
// transient. This is prepared initial data, not an electrostatic equilibrium.
for(let i=A;i<=R;i++){
  const f=Math.max(0,1-(((i-A)*d)/width)**2)**3;
  for(let j=0;j<J;j++){
    const z=j/J;
    p[i*stride+j]=f*(profile==='linear'?1-z*z:Math.cos(Math.PI*z/2));
  }
}
// Discrete Poynting check. The energy at n+1/2 uses the product of electric
// field gradients on the adjacent time levels, as required by leapfrog.
// Symmetry doubles the integral over z>=0. Units are pJ and ns.
const unit=1e-12/(2*Math.PI*8.8541878128e-12);
function energy(old,next){
  let sum=0;
  for(let i=1;i<=B;i++){
    const m=mass(i);
    for(let j=i<A?J:0;j<=B;j++){
      const k=stride*i+j;
      const up=i===A && j<J?side:m;
      const down=j===0||(j===J&&i<A)?0:(i===A&&j<=J?side:m);
      sum+=.5*(up+down)/s2*(next[k]-old[k])**2;
      if(j<B)sum+=up*(old[k+1]-old[k])*(next[k+1]-next[k]);
      if(i>A||j>=J){
        const rad=(j===0||(j===J&&i<=A)?.5:1)/(i-.5);
        sum+=rad*(old[k]-old[k-stride])*(next[k]-next[k-stride]);
      }
    }
  }
  return unit*sum/d;
}
// Outgoing energy per time step from the E cross H flux across both faces.
// Save P(n-1) on the boundary before overwriting it with P(n+1).
const past=new Float64Array(2*B+1);
let escaped=0,initialEnergy=0,maxBalanceError=0;
const frames=[];
let previousSample=0;
for(let n=0;n<=steps;n++){
  const remaining=steps-n;
  const imax=Math.min(R+n+1,B+remaining+1), jmax=Math.min(J+n+1,B+remaining+1);
  for(let l=0;l<=B;l++){
    past[l]=prev[B*stride+l];
    if(l)past[B+l]=prev[l*stride+B];
  }
  const record=n%(2*A)===0;
  if(record){
    const qAbove=[];
    for(let j=0;j<=J;j+=A)qAbove.push(+p[A*stride+j].toFixed(7));
    previousSample=prev[A*stride];
    frames.push({t:+(n*dt).toFixed(6),qAbove});
  }
  // Centered leapfrog. Half of a spatial step on the first update
  // imposes zero initial magnetic field, hence zero initial current.
  const factor=n===0?.5:1;
  for(let i=1;i<=imax;i++){
    const base=i*stride;
    const [lm,lp]=weights[i];
    function boundary(j,L,U,D,B){
      const k=base+j,v=p[k];
      const spatial=L*(p[k-stride]-v)+U*(p[k+stride]-v)
                  +D*(p[k-1]-v)+B*(p[k+1]-v);
      prev[k]=n===0?v+.5*spatial:2*v-prev[k]+spatial;
    }
    if(i>A)boundary(0,lm,lp,0,2*s2);
    if(i===A){
      boundary(0,0,wall[1],0,2*s2);
      for(let j=1;j<J;j++)boundary(j,...wall);
      boundary(J,...rim);
    }else if(i<A)boundary(J,lm,lp,0,2*s2);
    const stop=base+jmax;
    for(let k=base+(i>A?1:J+1);k<=stop;k++){
      const v=p[k];
      const spatial=lm*(p[k-stride]-v)+lp*(p[k+stride]-v)
                  +s2*(p[k-1]+p[k+1]-2*v);
      prev[k]=(n===0?v:2*v-prev[k])+factor*spatial;
    }
  }
  let flux=0;
  if(n>0)for(let l=0;l<=B;l++){
    const k=B*stride+l,v=l*stride+B;
    flux-=(l===0?.5:1)/(B+.5)*(p[k+stride]-p[k])*(prev[k]-past[l]);
    if(l)flux-=mass(l)*(p[v+1]-p[v])*(prev[v]-past[B+l]);
  }
  escaped+=unit*flux/d;
  if(record){
    const stored=energy(p,prev);
    if(n===0)initialEnergy=stored;
    maxBalanceError=Math.max(maxBalanceError,Math.abs(stored+escaped-initialEnergy)/initialEnergy);
    Object.assign(frames.at(-1),{
      current:n===0?0:+((prev[A*stride]-previousSample)/(2*dt)).toFixed(7),
      stored_pJ:stored, netOut_pJ:escaped, outwardPower_mW:unit*flux/(d*dt)
    });
  }
  [p,prev]=[prev,p];
}
console.log(JSON.stringify({radius_m:a,length_m:2*h,fieldWidth_m:width,
  spacing_m:d,timeStep_ns:dt,profile,energyBox_m:B*d,maxBalanceError,
  units:'ns, pC, mA',frames}));
