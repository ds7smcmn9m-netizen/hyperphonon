/* Hyperphonon numerical core, version 2.
 * Regular {p,q} spring networks in the hyperbolic plane (curvature -1) and, for
 * (p-2)(q-2) = 4, in the Euclidean plane. Displacements are written in intrinsic
 * orthonormal tangent frames; masses are uniform.
 *
 *   K = k C^T C + eta k a^2 A^T W A,     D = K / m
 *
 * C differentiates bond lengths and A the elementary 2*pi/q sectors. W holds the
 * angular weights: 1 for interior-centred sectors, beta for sectors centred on
 * the outer shell, optionally multiplied by bounded disorder. */
export const VERSION = '2.0.0';
export const MAX_SITES = 1400;
const TAU = 2 * Math.PI;
const add = (a,b) => [a[0]+b[0],a[1]+b[1]];
const sub = (a,b) => [a[0]-b[0],a[1]-b[1]];
const mul = (a,b) => [a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]];
const conj = a => [a[0],-a[1]];
const norm = a => Math.hypot(...a);
const div = (a,b) => {const t=b[0]*b[0]+b[1]*b[1]; return [(a[0]*b[0]+a[1]*b[1])/t,(a[1]*b[0]-a[0]*b[1])/t];};
const unit = a => {const r=norm(a);return [a[0]/r,a[1]/r];};

/* Hyperbolic (Poincaré disk) primitives. `translate(z,w)` applies the isometry
 * that sends the origin to z; `ray(z,w)` is the unit tangent at z towards w. */
export const translate = (z,w) => div(add(z,w),add([1,0],mul(conj(z),w)));
export const ray = (z,w) => unit(div(sub(w,z),sub([1,0],mul(conj(z),w))));
export const distance = (z,w) => 2*Math.asinh(norm(sub(w,z))/Math.sqrt((1-norm(z)**2)*(1-norm(w)**2)));
export const radius = z => 2*Math.atanh(norm(z));
const HYPERBOLIC = {flat:false,translate,ray,distance,radius};
const EUCLIDEAN = {flat:true,translate:add,ray:(z,w)=>unit(sub(w,z)),distance:(z,w)=>norm(sub(w,z)),radius:norm};
export const isFlat = (p,q) => (p-2)*(q-2) === 4;
export const geometry = flat => flat ? EUCLIDEAN : HYPERBOLIC;
/* Geometry of an existing patch; sessions saved by version 1 have no `flat` flag. */
export const patchGeometry = g => geometry(Boolean(g.flat));

export const ANGLE_SETS = ['all','interior','boundary','none'];
export const CONFIG_DEFAULTS = {center:'vertex',betaBoundary:1,angles:'all',disorder:0,seed:1};

export function validateConfig(c) {
  for (const [k,v] of Object.entries(CONFIG_DEFAULTS)) if (c[k] === undefined) c[k] = v;
  for (const k of ['p','q','layers','k','mass','eta','bins','radialBins','tolerance','betaBoundary','disorder','seed']) if (!Number.isFinite(c[k])) throw Error(`Invalid ${k}.`);
  if (![c.p,c.q,c.layers,c.bins,c.radialBins,c.seed].every(Number.isInteger)) throw Error('Polygon, coordination, layers, bin counts and seed must be integers.');
  if(c.p<3||c.p>12||c.q<3||c.q>14||(c.p-2)*(c.q-2)<4) throw Error('Choose a hyperbolic tiling, (p − 2)(q − 2) > 4, or a Euclidean one, (p − 2)(q − 2) = 4; p between 3 and 12, q between 3 and 14.');
  if(c.layers<1||c.layers>30) throw Error('Layers must be between 1 and 30.');
  if(c.k<=0||c.mass<=0||c.eta<0) throw Error('Spring stiffness and mass must be positive; angular stiffness cannot be negative.');
  if(c.k>1e6||c.k<1e-6||c.mass>1e6||c.mass<1e-6||c.eta>100) throw Error('Use k and mass between 10⁻⁶ and 10⁶ and eta between 0 and 100.');
  if(c.betaBoundary<0||c.betaBoundary>1e4) throw Error('The boundary angular multiplier β must lie between 0 and 10⁴.');
  if(c.disorder<0||c.disorder>=1) throw Error('Disorder amplitude must satisfy 0 ≤ amplitude < 1.');
  if(c.seed<0||c.seed>4294967295) throw Error('The disorder seed must be a 32-bit unsigned integer.');
  if(c.bins<5||c.bins>200||c.radialBins<2||c.radialBins>60) throw Error('Use 5–200 DOS bins and 2–60 radial bins.');
  if(c.tolerance<1e-14||c.tolerance>1e-2) throw Error('Squared-frequency tolerance must be between 10⁻¹⁴ and 10⁻².');
  if(!['ball','faces'].includes(c.convention)||!['free','clamped'].includes(c.boundary)||!['vector','scalar'].includes(c.model)) throw Error('Unknown model, shell convention, or boundary condition.');
  if(!['vertex','face'].includes(c.center))throw Error('Choose vertex-centered or face-centered construction.');
  if(!ANGLE_SETS.includes(c.angles))throw Error('Retained angular springs must be all, interior, boundary or none.');
  if(c.model==='scalar'&&c.eta!==0) throw Error('Angular stiffness is defined for the vector model. Set eta to zero for scalar calculations.');
  return c;
}

/* Deterministic 32-bit generator (mulberry32) for reproducible disorder. */
export function rng(seed){let a=seed>>>0;return()=>{a=(a+0x6D2B79F5)>>>0;let t=a;t=Math.imul(t^(t>>>15),t|1);t^=t+Math.imul(t^(t>>>7),t|61);return((t^(t>>>14))>>>0)/4294967296;};}

/* Grow a patch around a vertex or a complete polygon. `faces` adds, in each
 * layer, every polygon that touches a site of the previous layer; `ball` adds
 * graph neighbours. The outer shell is the last layer added. */
export function makePatch(p,q,layers,convention='faces',maxSites=MAX_SITES,center='vertex',checkCrossings=true) {
  if(!Number.isInteger(p)||!Number.isInteger(q)||p<3||q<3||(p-2)*(q-2)<4||!Number.isInteger(layers)||layers<1||!['ball','faces'].includes(convention)||!['vertex','face'].includes(center))throw Error('Invalid patch construction.');
  const flat=isFlat(p,q),G=geometry(flat);
  const a=flat?1:2*Math.acosh(Math.cos(Math.PI/p)/Math.sin(Math.PI/q)),rho=flat?1:Math.tanh(a/2);
  const roots=Array.from({length:q},(_,i)=>[Math.cos(TAU*i/q),Math.sin(TAU*i/q)]);
  const z=[],anchors=[],shells=[],cells=new Map(),tol=2e-10;
  const key=(x,y)=>`${x},${y}`;
  const vertex=(w,anchor,layer,create=true)=>{
    const x=Math.round(w[0]/tol),y=Math.round(w[1]/tol);
    for(let dx=-1;dx<=1;dx++)for(let dy=-1;dy<=1;dy++){
      const j=cells.get(key(x+dx,y+dy));
      if(j!==undefined&&norm(sub(w,z[j]))<2*tol) return j;
    }
    if(!create)return -1;
    if(z.length>=maxSites)throw Error(`This patch exceeds the limit of ${maxSites} sites. Reduce the layers, p, or q, or use the Node scripts for larger patches.`);
    if(!flat&&1-norm(w)<100*tol)throw Error('Poincaré coordinates have reached their numerical resolution. Reduce the patch size.');
    const i=z.length;cells.set(key(x,y),i);z.push(w);anchors.push(anchor);shells.push(layer);return i;
  };
  // Walk around one polygon starting from a site: p-1 further corners.
  const template=[];let prev=[0,0],cur=[rho,0];
  for(let s=0;s<(convention==='faces'&&p!==3?p-1:1);s++){
    const back=G.ray(cur,prev);template.push([cur,prev]);
    [prev,cur]=[cur,G.translate(cur,mul([rho,0],mul(back,roots[1])))];
  }
  if(center==='face'){
    // Circumradius of the seed polygon: cosh R = cot(pi/p) cot(pi/q), or a / (2 sin(pi/p)) when flat.
    const r=flat?a/(2*Math.sin(Math.PI/p)):Math.tanh(Math.acosh(1/(Math.tan(Math.PI/p)*Math.tan(Math.PI/q)))/2);
    const seed=Array.from({length:p},(_,i)=>[r*Math.cos(TAU*i/p),r*Math.sin(TAU*i/p)]);
    for(let i=0;i<p;i++)vertex(seed[i],G.ray(seed[i],seed[(i+p-1)%p]),0);
  }else vertex([0,0],[1,0],0);
  let start=0,end=z.length;
  for(let layer=1;layer<=layers;layer++){
    for(let i=start;i<end;i++)for(const [w,old] of template)for(const root of roots){
      const d=mul(anchors[i],root),site=G.translate(z[i],mul(w,d));
      vertex(site,G.ray(site,G.translate(z[i],mul(old,d))),layer);
    }
    start=end;end=z.length;
  }
  const edges=[],reverse=new Set();
  for(let i=0;i<z.length;i++)for(const r of roots){
    const j=vertex(G.translate(z[i],mul([rho,0],mul(anchors[i],r))),null,0,false);
    if(j>i)edges.push([i,j]);else if(j>=0&&j<i)reverse.add(`${j},${i}`);
  }
  if(edges.some(([i,j])=>!reverse.has(`${i},${j}`)))throw Error('Asymmetric neighbor lookup.');
  const degrees=new Array(z.length).fill(0);for(const [i,j]of edges){degrees[i]++;degrees[j]++;}
  let edgeError=0;
  for(const [i,j]of edges)edgeError=Math.max(edgeError,Math.abs(G.distance(z[i],z[j])-a));
  if(edgeError>2e-6||degrees.some(d=>d>q)||degrees.some((d,i)=>shells[i]<layers&&d!==q)) throw Error('Patch geometry failed validation.');
  // Planarity check in an embedding with straight geodesics (Klein disk, or the plane itself).
  const straight=flat?z:z.map(([x,y])=>{const s=2/(1+x*x+y*y);return [s*x,s*y];});
  const orient=(a,b,c)=>(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);
  let crossingCount=checkCrossings?0:null;
  if(checkCrossings)for(let h=0;h<edges.length;h++)for(let t=h+1;t<edges.length;t++){
    const[i,j]=edges[h],[u,v]=edges[t];if(i===u||i===v||j===u||j===v)continue;
    const a=orient(straight[i],straight[j],straight[u]),b=orient(straight[i],straight[j],straight[v]),c=orient(straight[u],straight[v],straight[i]),d=orient(straight[u],straight[v],straight[j]);
    if(a*b<0&&c*d<0)crossingCount++;
  }
  if(crossingCount)throw Error('The lattice contains crossing bonds.');
  const extent=flat?Math.max(1,...z.map(norm)):1;
  return {p,q,z,edges,layers:shells,degrees,boundary:shells.map(x=>x===layers),a,edgeError,convention,center,crossingCount,flat,extent};
}

function bondRow(g,i,j,dim,G=patchGeometry(g)) {
  if(dim===1)return [[i,1],[j,-1]];
  const a=G.ray(g.z[i],g.z[j]),b=G.ray(g.z[j],g.z[i]);
  return [[2*i,-a[0]],[2*i+1,-a[1]],[2*j,-b[0]],[2*j+1,-b[1]]];
}
/* One row per elementary sector whose two bonds are present. The derivative of
 * the sector angle follows from the (hyperbolic or Euclidean) cosine rule. */
function cornerRows(g){
  const G=patchGeometry(g),neighbors=g.z.map(()=>[]),rows=[];
  for(const[i,j]of g.edges){neighbors[i].push(j);neighbors[j].push(i);}
  for(let i=0;i<g.z.length;i++){
    const nn=neighbors[i].sort((j,k)=>{const a=G.ray(g.z[i],g.z[j]),b=G.ray(g.z[i],g.z[k]);return Math.atan2(a[1],a[0])-Math.atan2(b[1],b[0]);});
    if(nn.length<2)continue;
    for(let h=0;h<nn.length;h++){
      const j=nn[h],k=nn[(h+1)%nn.length],u=G.ray(g.z[i],g.z[j]),v=G.ray(g.z[i],g.z[k]);
      const turn=(Math.atan2(v[1],v[0])-Math.atan2(u[1],u[0])+TAU)%TAU;
      if(Math.abs(turn-TAU/g.q)>2e-6)continue;
      const a=G.distance(g.z[i],g.z[j]),b=G.distance(g.z[i],g.z[k]),d=G.distance(g.z[j],g.z[k]);
      const t=Math.acos(Math.max(-1,Math.min(1,u[0]*v[0]+u[1]*v[1])));
      let da,db,dd;
      if(G.flat){da=(Math.cos(t)/a-1/b)/Math.sin(t);db=(Math.cos(t)/b-1/a)/Math.sin(t);dd=d/(a*b*Math.sin(t));}
      else{da=(Math.cos(t)/Math.tanh(a)-Math.cosh(b)/Math.sinh(b))/Math.sin(t);db=(Math.cos(t)/Math.tanh(b)-Math.cosh(a)/Math.sinh(a))/Math.sin(t);dd=Math.sinh(d)/(Math.sinh(a)*Math.sinh(b)*Math.sin(t));}
      const row=new Map();
      for(const [x,y,w]of [[i,j,da],[i,k,db],[j,k,dd]])for(const[c,v]of bondRow(g,x,y,2,G))row.set(c,(row.get(c)||0)+w*v);
      rows.push({entries:[...row],center:i});
    }
  }
  return rows;
}

/* Every constraint row with its weight in D = K/m and its class:
 * 'bond', 'interior' (angle centred off the outer shell) or 'boundary'.
 * Rows excluded by `c.angles`, or carrying zero weight, are omitted. */
export function constraintRows(g,c){
  const dim=c.model==='scalar'?1:2,rows=[],kb=c.k/c.mass;
  for(const[i,j]of g.edges)rows.push({entries:bondRow(g,i,j,dim),weight:kb,kind:'bond'});
  if(dim===1)return {rows,angleCount:0,boundaryAngles:0};
  const corners=cornerRows(g),set=c.angles??'all',beta=c.betaBoundary??1,amp=c.disorder??0,next=amp?rng(c.seed??1):null,scale=c.k*g.a**2/c.mass;
  let boundaryAngles=0;
  for(const row of corners){
    const outer=g.boundary[row.center];if(outer)boundaryAngles++;
    // One random factor per boundary-centred sector, drawn in row order whether or not the row is retained.
    const factor=outer?beta*(next?1+amp*(2*next()-1):1):1;
    if(set==='none'||(set==='interior'&&outer)||(set==='boundary'&&!outer))continue;
    rows.push({entries:row.entries,weight:factor*scale,kind:outer?'boundary':'interior'});
  }
  return {rows,angleCount:corners.length,boundaryAngles};
}

/* Dense dynamical matrix on the free coordinates. Angular rows enter with
 * weight eta * (their class weight); a stiffness-free copy of the rows is
 * returned so that energies can be evaluated mode by mode. */
export function matrix(g,c){
  const dim=c.model==='scalar'?1:2;
  const active=[];for(let i=0;i<g.z.length;i++)if(c.boundary==='free'||!g.boundary[i])for(let d=0;d<dim;d++)active.push(dim*i+d);
  if(!active.length)throw Error('No free coordinates remain under this boundary condition.');
  const map=new Int32Array(dim*g.z.length).fill(-1);active.forEach((x,i)=>{map[x]=i;});
  const n=active.length,D=new Float64Array(n*n),{rows,angleCount,boundaryAngles}=constraintRows(g,{...c,model:dim===1?'scalar':'vector'});
  const used=[];
  for(const row of rows){
    const w=row.kind==='bond'?row.weight:row.weight*c.eta;if(!w)continue;
    used.push({entries:row.entries,weight:w,kind:row.kind});
    for(const[a,x]of row.entries){const i=map[a];if(i<0)continue;for(const[b,y]of row.entries){const j=map[b];if(j>=0)D[i*n+j]+=w*x*y;}}
  }
  return {D,active,dim,angleCount,boundaryAngles,rows:used};
}

/* Symmetric eigensolver: Householder tridiagonalization, implicit-shift QL, float64.
 * The work array is stored transposed, so every inner loop runs over contiguous
 * memory and each eigenvector ends up as one contiguous row. */
export function eighRows(input,n){
  const V=Float64Array.from(input),d=new Float64Array(n),e=new Float64Array(n);
  for(let j=0;j<n;j++)d[j]=V[(j)*n+(n-1)];
  for(let i=n-1;i>0;i--){
    let scale=0,h=0;for(let k=0;k<i;k++)scale+=Math.abs(d[k]);
    if(scale===0){e[i]=d[i-1];for(let j=0;j<i;j++){d[j]=V[(j)*n+(i-1)];V[(j)*n+i]=0;V[(i)*n+j]=0;}}
    else{
      for(let k=0;k<i;k++){d[k]/=scale;h+=d[k]*d[k];}
      let f=d[i-1],g=Math.sqrt(h);if(f>0)g=-g;
      e[i]=scale*g;h-=f*g;d[i-1]=f-g;for(let j=0;j<i;j++)e[j]=0;
      for(let j=0;j<i;j++){
        f=d[j];V[(i)*n+j]=f;g=e[j]+V[(j)*n+j]*f;
        for(let k=j+1;k<i;k++){g+=V[(j)*n+k]*d[k];e[k]+=V[(j)*n+k]*f;}
        e[j]=g;
      }
      f=0;for(let j=0;j<i;j++){e[j]/=h;f+=e[j]*d[j];}
      const hh=f/(h+h);for(let j=0;j<i;j++)e[j]-=hh*d[j];
      for(let j=0;j<i;j++){
        f=d[j];g=e[j];for(let k=j;k<i;k++)V[(j)*n+k]-=f*e[k]+g*d[k];
        d[j]=V[(j)*n+(i-1)];V[(j)*n+i]=0;
      }
    }d[i]=h;
  }
  for(let i=0;i<n-1;i++){
    V[(i)*n+(n-1)]=V[(i)*n+i];V[(i)*n+i]=1;const h=d[i+1];
    if(h!==0){for(let k=0;k<=i;k++)d[k]=V[(i+1)*n+k]/h;
      for(let j=0;j<=i;j++){let g=0;for(let k=0;k<=i;k++)g+=V[(i+1)*n+k]*V[(j)*n+k];for(let k=0;k<=i;k++)V[(j)*n+k]-=g*d[k];}}
    for(let k=0;k<=i;k++)V[(i+1)*n+k]=0;
  }
  for(let j=0;j<n;j++){d[j]=V[(j)*n+(n-1)];V[(j)*n+(n-1)]=0;}
  V[(n-1)*n+(n-1)]=1;e[0]=0;
  for(let i=1;i<n;i++)e[i-1]=e[i];e[n-1]=0;
  let f=0,tst=0;
  for(let l=0;l<n;l++){
    tst=Math.max(tst,Math.abs(d[l])+Math.abs(e[l]));let m=l;
    while(m<n&&Math.abs(e[m])>Number.EPSILON*tst)m++;
    if(m>l){let iter=0;do{
      if(++iter>100)throw Error('Eigensolver did not converge.');
      let g=d[l],p=(d[l+1]-g)/(2*e[l]),r=Math.hypot(p,1);if(p<0)r=-r;
      d[l]=e[l]/(p+r);d[l+1]=e[l]*(p+r);const dl1=d[l+1];let h=g-d[l];
      for(let i=l+2;i<n;i++)d[i]-=h;f+=h;
      p=d[m];let c=1,c2=1,c3=1,el1=e[l+1],s=0,s2=0;
      for(let i=m-1;i>=l;i--){
        c3=c2;c2=c;s2=s;g=c*e[i];h=c*p;r=Math.hypot(p,e[i]);e[i+1]=s*r;s=e[i]/r;c=p/r;
        p=c*d[i]-s*g;d[i+1]=h+s*(c*g+s*d[i]);
        for(let k=0;k<n;k++){h=V[(i+1)*n+k];V[(i+1)*n+k]=s*V[(i)*n+k]+c*h;V[(i)*n+k]=c*V[(i)*n+k]-s*h;}
      }
      p=-s*s2*c3*el1*e[l]/dl1;e[l]=s*p;d[l]=c*p;
    }while(Math.abs(e[l])>Number.EPSILON*tst);}
    d[l]+=f;e[l]=0;
  }
  const order=Array.from({length:n},(_,i)=>i).sort((a,b)=>d[a]-d[b]),values=order.map(i=>d[i]),rows=new Float64Array(n*n);
  for(let k=0;k<n;k++)rows.set(V.subarray(order[k]*n,order[k]*n+n),k*n);
  return {values,rows};
}
/* Same solver in the original layout: eigenvectors are columns of a row-major array. */
export function eigh(input,n){
  const {values,rows}=eighRows(input,n),vectors=new Float64Array(n*n);
  for(let k=0;k<n;k++)for(let i=0;i<n;i++)vectors[i*n+k]=rows[k*n+i];
  return {values,vectors};
}

/* Share of each mode's elastic energy in bonds, interior-centred angles and
 * boundary-centred angles. `rows` come from matrix(); `vector(k)` returns the
 * full displacement of mode k (zeros at clamped sites). */
export function energyFractions(rows,vector,count){
  const out=[];
  for(let k=0;k<count;k++){
    const u=vector(k),e={bond:0,interior:0,boundary:0};
    for(const row of rows){let s=0;for(const[c,x]of row.entries)s+=x*u[c];e[row.kind]+=row.weight*s*s;}
    const total=e.bond+e.interior+e.boundary;
    out.push(total>0?{bond:e.bond/total,interior:e.interior/total,boundary:e.boundary/total,total}:{bond:0,interior:0,boundary:0,total:0});
  }
  return out;
}

export function calculate(c,progress=()=>{},maxSites=MAX_SITES){
  validateConfig(c);progress('Growing the patch…');
  const g=makePatch(c.p,c.q,c.layers,c.convention,maxSites,c.center);progress(`Building ${g.z.length} sites…`);
  const {D,active,dim,angleCount,boundaryAngles,rows}=matrix(g,c),n=active.length;progress(`Solving ${n} displacement coordinates…`);
  const {values,rows:vec}=eighRows(D,n);
  const eigenvectors=Array.from({length:n},(_,k)=>{
    const u=new Array(dim*g.z.length).fill(0);for(let j=0;j<n;j++)u[active[j]]=vec[k*n+j];return u;
  });
  progress('Evaluating mode weights and strain energies…');
  const energy=energyFractions(rows,k=>eigenvectors[k],n);
  const modes=values.map((lambda,k)=>{
    const u=eigenvectors[k],weights=g.z.map((_,i)=>{let w=0;for(let d=0;d<dim;d++)w+=u[dim*i+d]**2;return w;});
    const ipr=weights.reduce((a,b)=>a+b*b,0),bw=weights.reduce((a,b,i)=>a+(g.boundary[i]?b:0),0),zero=Math.abs(lambda)<=c.tolerance;
    return {index:k,lambda,omega:Math.sqrt(Math.max(0,lambda)),zero,unstable:lambda < -c.tolerance,ipr,participation:1/(g.z.length*ipr),boundaryWeight:bw,
      bondEnergy:zero?0:energy[k].bond,interiorAngleEnergy:zero?0:energy[k].interior,boundaryAngleEnergy:zero?0:energy[k].boundary};
  });
  const scale=Math.max(1,...values.map(Math.abs));let residual=0;
  for(const k of [...new Set([0,Math.floor(n/2),n-1])]){
    let r2=0;for(let i=0;i<n;i++){let s=0;for(let j=0;j<n;j++)s+=D[i*n+j]*vec[k*n+j];r2+=(s-values[k]*vec[k*n+i])**2;}residual=Math.max(residual,Math.sqrt(r2)/scale);
  }
  const positive=modes.filter(m=>!m.zero&&!m.unstable);
  return {version:VERSION,config:{...c},patch:g,dim,active,values,modes,eigenvectors,
    summary:{sites:g.z.length,edges:g.edges.length,dof:n,angles:angleCount,boundaryAngles,retainedAngles:rows.filter(r=>r.kind!=='bond').length,
      zeroModes:modes.filter(m=>m.zero).length,unstableModes:modes.filter(m=>m.unstable).length,maxwellCount:dim===2?dim*g.z.length-g.edges.length:0,
      boundaryFraction:g.boundary.filter(Boolean).length/g.z.length,omegaMin:positive[0]?.omega??0,omegaMax:modes[n-1].omega,edgeError:g.edgeError,eigenResidual:residual,kTheta:c.eta*c.k*g.a**2,crossingCount:g.crossingCount}};
}

export function histogram(result,bins=result.config.bins){
  const max=result.summary.omegaMax||1,width=max/bins;
  const rows=Array.from({length:bins},(_,i)=>({lower:i*width,upper:(i+1)*width,center:(i+.5)*width,count:0,density:0}));
  for(const m of result.modes)rows[Math.min(bins-1,Math.floor(m.omega/width))].count++;
  for(const r of rows)r.density=r.count/(result.modes.length*width);return rows;
}
export function radialProfile(r,indices,bins=r.config.radialBins){
  const G=patchGeometry(r.patch),radii=r.patch.z.map(G.radius),max=Math.max(...radii)||1,width=max/bins;
  const rows=Array.from({length:bins},(_,i)=>({lower:i*width,upper:(i+1)*width,radius:(i+.5)*width,sites:0,totalWeight:0,meanWeight:0}));
  for(let i=0;i<radii.length;i++){
    const row=rows[Math.min(bins-1,Math.floor(radii[i]/width))];row.sites++;
    for(const k of indices)for(let d=0;d<r.dim;d++)row.totalWeight+=r.eigenvectors[k][r.dim*i+d]**2/indices.length;
  }
  for(const row of rows)row.meanWeight=row.sites?row.totalWeight/row.sites:0;return rows;
}
export function sweep(config,min,max,steps,progress=()=>{},maxSites=MAX_SITES){
  if(config.model!=='vector')throw Error('Angular sweeps require the vector model.');
  if(!Number.isFinite(min)||!Number.isFinite(max)||min<=0||max<=min||!Number.isInteger(steps)||steps<2||steps>20)throw Error('Use 2–20 logarithmic steps with 0 < minimum eta < maximum eta.');
  validateConfig(config);
  const g=makePatch(config.p,config.q,config.layers,config.convention,maxSites,config.center),rows=[];
  for(let i=0;i<steps;i++){
    const eta=Math.exp(Math.log(min)+(Math.log(max)-Math.log(min))*i/(steps-1));
    progress(`Angular sweep ${i+1} of ${steps}…`);
    const {D,active}=matrix(g,{...config,eta}),{values}=eighRows(D,active.length),frequencies=values.map(v=>Math.sqrt(Math.max(0,v))),positive=frequencies.filter((_,k)=>Math.abs(values[k])>config.tolerance);
    rows.push({eta,frequencies,zeroModes:values.filter(v=>Math.abs(v)<=config.tolerance).length,omegaMin:positive[0]??0,omegaMax:frequencies[frequencies.length-1]});
  }
  return {config:{...config},min,max,steps,rows};
}
