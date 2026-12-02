/* Cheng et al., arXiv:2203.15208v1 Appendix B. Two published unitary
 * representation families; positive compatibility Gram construction. */
import {eigh} from './physics.js';
const plus=(a,b)=>[a[0]+b[0],a[1]+b[1]],times=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],conj=a=>[a[0],-a[1]],scale=(a,x)=>[a[0]*x,a[1]*x];
const identity=d=>Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>[+(i===j),0]));
function product(a,b){const d=a.length;return a.map((r,i)=>r.map((_,j)=>{let z=[0,0];for(let k=0;k<d;k++)z=plus(z,times(a[i][k],b[k][j]));return z;}));}
const inverse=a=>a.map((r,i)=>r.map((_,j)=>conj(a[j][i]))); // unitary families only
function realProduct(a,b){return a.map((r,i)=>r.map((_,j)=>r.reduce((s,v,k)=>s+v*b[k][j],0)));}
const rotation=t=>[[1,0,0],[0,Math.cos(t),-Math.sin(t)],[0,Math.sin(t),Math.cos(t)]];
const length=2*Math.acosh(Math.cos(Math.PI/7)/Math.sin(Math.PI/14)),boost=[[Math.cosh(length),Math.sinh(length),0],[Math.sinh(length),Math.cosh(length),0],[0,0,1]];
const generators=[7,11,15,19,-5,-1,3].map(x=>[rotation(2*Math.PI/7),rotation(-x*Math.PI/14),boost,rotation(x*Math.PI/14)].reduce(realProduct));
const alpha=generators.map(g=>[g[1][0]/Math.sinh(length),g[2][0]/Math.sinh(length)]);
const bar=generators.map(g=>[-g[0][1]/Math.sinh(length),-g[0][2]/Math.sinh(length)]);
const words=['b1- b2- b1','b1- b2 b3- b2 a2- b2- b2- b1','b1- b2 b1 a1- b3- b1 a1 b1- a1- a3- a2- b2- b1','b1- b2 b2 a2 b2- b1 a1 b1- a1- a3- a2- b2- b1','b1- b2 a2 a3 a1 b1 a1- b1- b3 a3- a2- b2- b1','b1- b2 a2 a3 a1 b1 a1- b1- b3','b1- b2 a2 a3 a1 b2- b1'];
export function chengPoint(value,dimension=1){
  const d=dimension,I=identity(d),f=Object.fromEntries(['a1','a2','a3','b1','b2','b3'].map(n=>[n,I]));
  if(d===1)f.a1=[[[Math.cos(value),Math.sin(value)]]];
  else if(d===2){const c=Math.cos(value),s=Math.sin(value);f.a1=[[[c,0],[0,s]],[[0,s],[c,0]]];f.a2=[[[c,0],[s,0]],[[-s,0],[c,0]]];f.a3=[[[c,s],[0,0]],[[0,0],[c,-s]]];f.b3=[[[c,-s],[0,0]],[[0,0],[c,-s]]];}
  else throw Error('Choose representation dimension 1 or 2.');
  const reps=words.map(word=>inverse(word.split(' ').map(token=>token.endsWith('-')?inverse(f[token.slice(0,2)]):f[token]).reduce(product)));
  const C=[];for(let j=0;j<7;j++){const rep=inverse(reps[j]);for(let row=0;row<d;row++)C.push(Array.from({length:2*d},(_,col)=>{const component=Math.floor(col/d),k=col%d;return plus([row===k?-alpha[j][component]:0,0],scale(rep[k][row],-bar[j][component]));}));}
  const n=2*d,D=Array.from({length:n},()=>Array.from({length:n},()=>[0,0]));
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)for(const row of C)D[i][j]=plus(D[i][j],times(conj(row[i]),row[j]));
  const real=Array.from({length:2*n},(_,i)=>Array.from({length:2*n},(_,j)=>{const z=D[i%n][j%n];return i<n?(j<n?z[0]:-z[1]):(j<n?z[1]:z[0]);}));
  const values=eigh(real.flat(),2*n).values,eigenvalues=Array.from({length:n},(_,i)=>(values[2*i]+values[2*i+1])/2);
  let relationError=0;for(const order of[[4,1,5,2,6,0,3],[4,2,0,5,3,1,6]]){const v=order.map(i=>reps[i]).reduce(product);for(let i=0;i<d;i++)for(let j=0;j<d;j++)relationError=Math.max(relationError,Math.hypot(v[i][j][0]-+(i===j),v[i][j][1]));}
  return{eigenvalues,relationError};
}
export function chengBands(options={}){
  const c={samples:201,k:1,mass:1,min:0,max:2*Math.PI,...options};
  if(!Number.isInteger(c.samples)||c.samples<10||c.samples>1001||![c.k,c.mass,c.min,c.max].every(Number.isFinite)||c.k<=0||c.mass<=0||c.max<=c.min||Math.abs(c.min)>100||Math.abs(c.max)>100)throw Error('Use 10–1001 samples, positive k and mass, and an increasing finite parameter range.');
  const rows=[];let relationError=0;for(const dimension of[1,2])for(let i=0;i<c.samples;i++){const parameter=c.min+(c.max-c.min)*i/(c.samples-1),r=chengPoint(parameter,dimension);relationError=Math.max(relationError,r.relationError);rows.push({dimension,parameter,frequencies:r.eigenvalues.map(v=>Math.sqrt(Math.max(0,v*c.k/c.mass)))});}
  return{settings:c,rows,relationError,bondLength:length,provenance:'Cheng et al. (2022), arXiv:2203.15208v1 Appendix B; mechanical {7,14} lattice, {14,7} translation-cell tiling; two unitary families, not the complete representation space.'};
}
