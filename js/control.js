/* Angular-constraint analyses used in the manuscript: frequency windows of the
 * lifted group, boundary-stiffness sweeps, subspace overlaps, strain-energy
 * sensitivities, bounded stiffness disorder and rigidity counts.
 * Everything here works on free vector patches and reuses the numerical core. */
import {makePatch,matrix,eighRows,validateConfig,constraintRows,ANGLE_SETS,MAX_SITES} from './physics.js';

/* Internal central-force mechanisms of a free patch, 2N - E - 3. The count
 * assumes independent bond rows; rigidityCounts() checks it numerically. */
export const liftedCount = g => 2*g.z.length-g.edges.length-3;

/* Lowest and highest `fraction` of the modes [first, first+count), rounded up
 * and extended to complete multiplets. Ranges are half-open index pairs. */
export function frequencyWindows(values,first,count,fraction=.1,tol=1e-10){
  const end=first+count,size=Math.ceil(count*fraction);
  let lo=first+size;while(lo<end&&Math.abs(values[lo]-values[lo-1])<tol)lo++;
  let up=end-size;while(up>first&&Math.abs(values[up]-values[up-1])<tol)up--;
  return {lower:[first,lo],upper:[up,end]};
}
export function multiplets(values,first,count,tol=1e-10){
  const out=[];let start=first;
  for(let k=first+1;k<=first+count;k++)if(k===first+count||Math.abs(values[k]-values[k-1])>=tol){out.push([start,k]);start=k;}
  return out;
}

function prepare(c,maxSites){
  validateConfig(c);
  if(c.model!=='vector'||c.boundary!=='free')throw Error('These analyses use the free vector model.');
  return makePatch(c.p,c.q,c.layers,c.convention,maxSites,c.center,false);
}
export function solve(g,c){
  const {D,active,rows}=matrix(g,c),n=active.length,{values,rows:V}=eighRows(D,n);
  return {values,V,n,rows};
}
const span=([a,b])=>Array.from({length:b-a},(_,i)=>a+i);
const mean=a=>a.reduce((s,x)=>s+x,0)/a.length;
export function boundaryWeight(g,s,k){
  let w=0;const o=k*s.n;for(let i=0;i<g.z.length;i++)if(g.boundary[i])w+=s.V[o+2*i]**2+s.V[o+2*i+1]**2;return w;
}
/* Fraction of the elastic energy of mode k stored in boundary-centred angles. */
export function boundaryEnergy(s,k){
  if(!(s.values[k]>0))return 0;let e=0;const o=k*s.n;
  for(const row of s.rows)if(row.kind==='boundary'){let t=0;for(const[c,x]of row.entries)t+=x*s.V[o+c];e+=row.weight*t*t;}
  return e/s.values[k];
}
/* Mean squared projection of the subspace B (modes rb of solution b) onto the
 * subspace A (modes ra of solution a): ||A^T B||_F^2 / dim B. */
export function overlap(a,ra,b,rb){
  let sum=0;const n=a.n;
  for(let i=ra[0];i<ra[1];i++)for(let j=rb[0];j<rb[1];j++){let d=0;const oi=i*n,oj=j*n;for(let k=0;k<n;k++)d+=a.V[oi+k]*b.V[oj+k];sum+=d*d;}
  return sum/(rb[1]-rb[0]);
}

function describe(g,s,nl,fraction){
  const w=frequencyWindows(s.values,3,nl,fraction),fb=span([3,3+nl]).map(k=>boundaryEnergy(s,k)),bw=span([3,3+nl]).map(k=>boundaryWeight(g,s,k));
  const pick=(arr,r)=>mean(arr.slice(r[0]-3,r[1]-3)),om=k=>Math.sqrt(Math.max(0,s.values[k]));
  return {windows:w,fb,bw,row:{upperCount:w.upper[1]-w.upper[0],lowerCount:w.lower[1]-w.lower[0],upperWeight:pick(bw,w.upper),lowerWeight:pick(bw,w.lower),groupWeight:mean(bw),
    upperEnergy:pick(fb,w.upper),softWeight:pick(bw,[3,5]),softEnergy:pick(fb,[3,5]),omegaMin:om(3),omegaTop:om(3+nl-1),omegaNext:om(3+nl),
    boundaryDominated:fb.filter(x=>x>.5).length,zeroModes:s.values.filter(v=>Math.abs(v)<1e-10).length}};
}

/* Sweep the boundary angular multiplier. Windows are selected anew at each
 * multiplier; overlaps compare them with the solution at `reference`. */
export function betaSweep(c,betas,{reference=1,fraction=.1,progress=()=>{},maxSites=MAX_SITES}={}){
  if(!Array.isArray(betas)||!betas.length||betas.length>40||betas.some(b=>!Number.isFinite(b)||b<=0))throw Error('Supply 1–40 positive boundary multipliers.');
  const g=prepare(c,maxSites),nl=liftedCount(g);
  if(!(c.eta>0)||c.angles!=='all')throw Error('Boundary sweeps need eta > 0 with every angular spring retained.');
  if(nl<10)throw Error('This patch has too few central-force mechanisms for frequency windows of the lifted group.');
  progress(`Reference solve at β = ${reference} · ${g.z.length} sites…`);
  const ref=solve(g,{...c,betaBoundary:reference}),r0=describe(g,ref,nl,fraction),rows=[],flow=[];
  betas.forEach((beta,i)=>{
    progress(`Boundary multiplier ${i+1} of ${betas.length} · β = ${beta}…`);
    const s=beta===reference?ref:solve(g,{...c,betaBoundary:beta}),d=beta===reference?r0:describe(g,s,nl,fraction);
    rows.push({beta,...d.row,overlapUpper:overlap(ref,r0.windows.upper,s,d.windows.upper),overlapLifted:overlap(ref,[3,3+nl],s,d.windows.upper),overlapSoft:overlap(ref,[3,5],s,[3,5])});
    flow.push({beta,omega:span([3,3+nl]).map(k=>Math.sqrt(Math.max(0,s.values[k]))),fb:d.fb,bw:d.bw});
  });
  return {config:{...c},reference,fraction,sites:g.z.length,edges:g.edges.length,lifted:nl,boundaryFraction:g.boundary.filter(Boolean).length/g.z.length,rows,flow};
}

/* Zero modes left by each retained set of angular springs, from the Gram
 * matrix of the stacked bond and angle rows (unit weights). Counts are given
 * for three relative eigenvalue thresholds (1e-14 to 1e-12 of the largest Gram
 * eigenvalue, i.e. singular values 1e-7 to 1e-6); they include the rigid motions. */
export function rigidityCounts(c,{progress=()=>{},maxSites=MAX_SITES,thresholds=[1e-14,1e-13,1e-12]}={}){
  const g=prepare(c,maxSites),n=2*g.z.length,out=[];
  for(const set of ANGLE_SETS){
    progress(`Rigidity count · ${set} angles…`);
    const {rows}=constraintRows(g,{...c,angles:set,betaBoundary:1,disorder:0}),G=new Float64Array(n*n);
    for(const row of rows)for(const[a,x]of row.entries)for(const[b,y]of row.entries)G[a*n+b]+=x*y;
    const {values}=eighRows(G,n),top=values[n-1];
    out.push({set,rows:rows.length,angleRows:rows.length-g.edges.length,zeroModes:thresholds.map(t=>values.filter(v=>v<=t*top).length),smallestPositive:values.find(v=>v>thresholds[thresholds.length-1]*top)??0});
  }
  return {config:{...c},sites:g.z.length,edges:g.edges.length,maxwell:n-g.edges.length,thresholds,rows:out};
}

/* Hellmann–Feynman check: d ln(omega) / d ln(beta) = f_b / 2, compared with
 * centred differences at beta (1 ± h), averaged over complete multiplets. */
export function sensitivity(c,{h=3e-4,progress=()=>{},maxSites=MAX_SITES}={}){
  if(!(h>0&&h<.5))throw Error('Choose a relative step 0 < h < 0.5.');
  const g=prepare(c,maxSites),nl=liftedCount(g),beta=c.betaBoundary;
  if(!(c.eta>0)||c.angles!=='all'||nl<1)throw Error('The sensitivity check needs a lifted group: eta > 0, all angles, central-force mechanisms.');
  progress('Sensitivity · baseline…');const s=solve(g,c),groups=multiplets(s.values,3,nl);
  progress('Sensitivity · perturbed spectra…');
  const plus=solve(g,{...c,betaBoundary:beta*(1+h)}).values,minus=solve(g,{...c,betaBoundary:beta*(1-h)}).values,den=Math.log(1+h)-Math.log(1-h);
  const rows=groups.map(r=>{
    const ks=span(r),predicted=mean(ks.map(k=>boundaryEnergy(s,k)))/2;
    const finite=(mean(ks.map(k=>Math.log(plus[k])))-mean(ks.map(k=>Math.log(minus[k]))))/(2*den);
    return {first:r[0],size:r[1]-r[0],omega:Math.sqrt(mean(ks.map(k=>s.values[k]))),boundaryWeight:mean(ks.map(k=>boundaryWeight(g,s,k))),predicted,finiteDifference:finite,error:Math.abs(finite-predicted)};
  });
  return {config:{...c},h,sites:g.z.length,modes:nl,multiplets:rows.length,maxError:Math.max(...rows.map(r=>r.error)),rows};
}

/* Independent bounded disorder on the boundary-centred angular stiffnesses:
 * factors beta (1 + xi), xi uniform on [-amplitude, amplitude]. Pattern j uses
 * seed + j and is reused at every multiplier. */
export function disorderEnsemble(c,{amplitude=.3,count=12,seed=1,betas=[.5,1,2],fraction=.1,progress=()=>{},maxSites=MAX_SITES}={}){
  if(!(amplitude>0&&amplitude<1)||!Number.isInteger(count)||count<1||count>200)throw Error('Use 0 < amplitude < 1 and 1–200 disorder patterns.');
  const g=prepare(c,maxSites),nl=liftedCount(g);
  if(!(c.eta>0)||c.angles!=='all'||nl<10)throw Error('Disorder tests need a lifted group: eta > 0, all angles, central-force mechanisms.');
  const rows=[];
  for(const beta of betas)for(let j=0;j<count;j++){
    progress(`Disorder · β = ${beta} · pattern ${j+1} of ${count}…`);
    const s=solve(g,{...c,betaBoundary:beta,disorder:amplitude,seed:seed+j}),d=describe(g,s,nl,fraction).row;
    rows.push({beta,pattern:j,seed:seed+j,upperWeight:d.upperWeight,softWeight:d.softWeight,omegaTop:d.omegaTop,omegaNext:d.omegaNext,spacing:d.omegaNext-d.omegaTop,zeroModes:d.zeroModes});
  }
  const summary=betas.map(beta=>{const r=rows.filter(x=>x.beta===beta),u=r.map(x=>x.upperWeight);return {beta,min:Math.min(...u),max:Math.max(...u),mean:mean(u),softMin:Math.min(...r.map(x=>x.softWeight)),spacingMin:Math.min(...r.map(x=>x.spacing))};});
  return {config:{...c},amplitude,count,seed,sites:g.z.length,lifted:nl,rows,summary};
}

/* Fractions of all modes below given frequency thresholds, with the mean
 * outer-shell weight of the non-rigid modes below each threshold. */
export function thresholdCounts(c,thresholds,{maxSites=MAX_SITES}={}){
  const g=prepare(c,maxSites),s=solve(g,c),om=s.values.map(v=>Math.sqrt(Math.max(0,v)));
  return {sites:g.z.length,softest:om[3],zeroModes:s.values.filter(v=>Math.abs(v)<1e-10).length,lambdaMax:s.values[s.n-1],
    rows:thresholds.map(t=>{const idx=om.map((w,k)=>w<t?k:-1).filter(k=>k>=0),inner=idx.filter(k=>k>=3);
      return {threshold:t,count:idx.length,fraction:idx.length/s.n,boundaryWeight:inner.length?mean(inner.map(k=>boundaryWeight(g,s,k))):0};})};
}
