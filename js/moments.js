import {makePatch,eigh,constraintRows} from './physics.js';
import {BULK37} from './moment-reference.js';
export const MOMENT_DEFAULTS={source:'reference',E0:9.1984,min:8,max:15,degree:2,A:2.65e-7,beta:.55,alpha:-2,exactThrough:0,weighting:'profile',covariance:'absolute',distribution:'normal',confidence:99,correlation:'diagonal',floor:1e-12,ratioSigma:1e-5,customWeights:'',customMoments:'',site:0,p:3,q:7,layers:8,center:'vertex',k:1,eta:0,mass:1};
const SCALE=10n**50n;
function decimal(s){
  const match=String(s).trim().match(/^([+-]?)(\d*)(?:\.(\d*))?(?:[eE]([+-]?\d+))?$/);
  if(!match||!(match[2]||match[3])||String(s).length>450)throw Error('Invalid moment number.');
  const exp=Number(match[4]||0)-(match[3]||'').length+50;
  if(Math.abs(exp)>800)throw Error('Moment exponent is too large.');
  let n=BigInt((match[2]||'0')+(match[3]||''));n=exp>=0?n*10n**BigInt(exp):n/10n**BigInt(-exp);return match[1]==='-'?-n:n;
}
export function shiftedMoments(mu,E0,max){
  const e=decimal(E0);if(e<=0)throw Error('E0 must be positive.');const raw=mu.slice(0,max+1).map(decimal),h=[];
  for(let n=0;n<=max;n++){let sum=0n,comb=1n,ep=1n,sp=1n;
    for(let j=0;j<=n;j++){sum+=(j%2?-1n:1n)*comb*raw[j]*sp/ep;comb=comb*BigInt(n-j)/BigInt(j+1);ep*=e;sp*=SCALE;}
    const v=Number(sum)/1e50;if(!(v>0)&&n>0)throw Error('Nonpositive shifted moment. Check E0, source precision, and order.');h.push(v);
  }return h;
}
function logGamma(z){const a=[676.5203681218851,-1259.1392167224028,771.3234287776531,-176.6150291621406,12.507343278686905,-.13857109526572012,9.984369578019572e-6,1.5056327351493116e-7];if(z<.5)return Math.log(Math.PI)-Math.log(Math.sin(Math.PI*z))-logGamma(1-z);z--;let x=.9999999999998099;for(let i=0;i<a.length;i++)x+=a[i]/(z+i+1);const t=z+7.5;return .5*Math.log(2*Math.PI)+(z+.5)*Math.log(t)-t+Math.log(x);}
function betaCF(a,b,x){let c=1,d=1-(a+b)*x/(a+1);if(Math.abs(d)<1e-30)d=1e-30;d=1/d;let h=d;for(let m=1;m<300;m++){for(const aa of[m*(b-m)*x/((a+2*m-1)*(a+2*m)),-(a+m)*(a+b+m)*x/((a+2*m)*(a+2*m+1))]){d=1+aa*d;if(Math.abs(d)<1e-30)d=1e-30;c=1+aa/c;if(Math.abs(c)<1e-30)c=1e-30;d=1/d;const delta=d*c;h*=delta;if(m>2&&Math.abs(delta-1)<1e-14&&aa<0)return h;}}return h;}
function regBeta(x,a,b){if(x<=0)return 0;if(x>=1)return 1;const f=Math.exp(logGamma(a+b)-logGamma(a)-logGamma(b)+a*Math.log(x)+b*Math.log1p(-x));return x<(a+1)/(a+b+2)?f*betaCF(a,b,x)/a:1-f*betaCF(b,a,1-x)/b;}
export function quantile(confidence,distribution='normal',df=5){
  const prob=.5+confidence/200;if(!(prob>.5&&prob<1))throw Error('Confidence must lie between 0 and 100%.');
  if(distribution==='student'){if(df<1)throw Error('Not enough residual degrees of freedom.');let low=0,high=1;const cdf=t=>1-.5*regBeta(df/(df+t*t),df/2,.5);while(cdf(high)<prob&&high<1e6)high*=2;for(let j=0;j<90;j++){const mid=(low+high)/2;if(cdf(mid)<prob)low=mid;else high=mid;}return(low+high)/2;}
  if(distribution!=='normal')throw Error('Unknown interval distribution.');
  const q=1-prob,t=Math.sqrt(-2*Math.log(q)),c=[-7.784894002430293e-3,-.3223964580411365,-2.400758277161838,-2.549732539343734,4.374664141464968,2.938163982698783],d=[7.784695709041462e-3,.3224671290700398,2.445134137142996,3.754408661907416];
  if(q<.02425)return -(((((c[0]*t+c[1])*t+c[2])*t+c[3])*t+c[4])*t+c[5])/((((d[0]*t+d[1])*t+d[2])*t+d[3])*t+1);
  const x=prob-.5,r=x*x,a=[-39.69683028665376,220.9460984245205,-275.9285104469687,138.357751867269,-30.66479806614716,2.506628277459239],b=[-54.47609879822406,161.5858368580409,-155.6989798598866,66.80131188771972,-13.28068155288572];return (((((a[0]*r+a[1])*r+a[2])*r+a[3])*r+a[4])*r+a[5])*x/(((((b[0]*r+b[1])*r+b[2])*r+b[3])*r+b[4])*r+1);
}
function qr(A,y){
  const m=A.length,p=A[0].length,Q=Array.from({length:m},()=>new Array(p).fill(0)),R=Array.from({length:p},()=>new Array(p).fill(0));
  for(let j=0;j<p;j++){const v=A.map(r=>r[j]);for(let pass=0;pass<2;pass++)for(let k=0;k<j;k++){let t=0;for(let i=0;i<m;i++)t+=Q[i][k]*v[i];R[k][j]+=t;for(let i=0;i<m;i++)v[i]-=t*Q[i][k];}const norm=Math.hypot(...v);if(norm<1e-13)throw Error('Fit design is singular. Reduce the polynomial degree or change the fit window.');R[j][j]=norm;for(let i=0;i<m;i++)Q[i][j]=v[i]/norm;}
  const solve=b=>{const v=[...b];for(let i=p-1;i>=0;i--){for(let j=i+1;j<p;j++)v[i]-=R[i][j]*v[j];v[i]/=R[i][i];}return v;};
  const coefficients=solve(Array.from({length:p},(_,j)=>Q.reduce((s,r,i)=>s+r[j]*y[i],0))),inv=Array.from({length:p},()=>new Array(p).fill(0));
  for(let j=0;j<p;j++){const v=solve(Array.from({length:p},(_,i)=>+(i===j)));for(let i=0;i<p;i++)inv[i][j]=v[i];}
  const covariance=inv.map(a=>inv.map(b=>a.reduce((s,v,i)=>s+v*b[i],0)));return{coefficients,covariance};
}
export function parseMomentTable(text){
  let mu=[],sigma=[];
  if(text.trim().startsWith('{')){const d=JSON.parse(text);mu=d.mu;sigma=d.sigma||[];}
  else for(const line of text.trim().split(/\r?\n/)){if(!line.trim()||/^\s*(j|n|order)\b/i.test(line))continue;const a=line.trim().split(/[;,\s]+/);const n=Number(a[0]);if(n!==mu.length)throw Error('Moment rows must have consecutive orders starting at zero.');mu.push(a[1]);if(a[2]!==undefined)sigma.push(Number(a[2]));}
  if(!Array.isArray(mu)||mu.length<4||mu.length>41||mu.some(x=>!Number.isFinite(Number(x))||Number(x)<=0)||Math.abs(Number(mu[0])-1)>1e-12)throw Error('Supply 4–41 positive moments, with μ0 = 1.');
  if(sigma.length&&(sigma.length!==mu.length||sigma.some(x=>!Number.isFinite(x)||x<0)))throw Error('Supply one nonnegative sigma for each moment.');return{mu:mu.map(String),sigma};
}
export function validateMomentSettings(s){
  for(const k of['E0','min','max','degree','A','beta','alpha','exactThrough','confidence','floor','ratioSigma','mass'])if(!Number.isFinite(s[k]))throw Error(`Invalid moment setting: ${k}.`);
  if(![s.min,s.max,s.degree,s.exactThrough].every(Number.isInteger)||s.min<1||s.max>40||s.max<s.min||s.degree<1||s.degree>5||s.max-s.min+1<s.degree+3||s.exactThrough<0||s.exactThrough>2)throw Error('Choose orders 1–40, degree 1–5, and at least degree + 3 fitted points.');
  if(s.E0<=0||s.E0>1e8||s.A<=0||s.A>1||Math.abs(s.beta)>5||Math.abs(s.alpha)>10||s.mass<=0||s.confidence<50||s.confidence>99.99||s.floor<1e-16||s.floor>1e-3||s.ratioSigma<=0)throw Error('Moment scale, error profile, confidence, or mass is outside the supported range.');
  if(!['reference','current','generated','import'].includes(s.source)||!['profile','equal','custom','sigma'].includes(s.weighting)||!['absolute','residual'].includes(s.covariance)||!['normal','student'].includes(s.distribution)||!['diagonal','full'].includes(s.correlation))throw Error('Unknown moment-analysis option.');return s;
}
export function fitMoments(data,settings){
  const s={...MOMENT_DEFAULTS,...settings};validateMomentSettings(s);const mu=data.mu.map(String),max=s.max;if(mu.length<=max)throw Error(`This source supports orders only through ${mu.length-1}.`);
  if(s.correlation==='full'&&['equal','custom'].includes(s.weighting))throw Error('Full covariance requires a raw-error profile or an imported sigma array.');
  const warnings=[...(data.warnings||[])];if(data.safeOrder!==undefined&&max>data.safeOrder)warnings.push(`Order ${max} exceeds the boundary-independent limit ${data.safeOrder}; this is a finite-patch fit.`);
  if(data.upperBound&&s.E0<data.upperBound)throw Error(`E0 must be at least ${data.upperBound} for this source's spectral bound.`);
  const h=data.h&&data.E0===s.E0?data.h.slice(0,max+1):shiftedMoments(mu,s.E0,max),orders=Array.from({length:max-s.min+1},(_,i)=>s.min+i),F=orders.map(n=>h[n-1]/h[n]),m=orders.length,p=s.degree+1;
  let C=Array.from({length:m},()=>new Array(m).fill(0)),absoluteScale=1,rawSigma=new Array(max+1).fill(0);
  if(s.weighting==='equal'||s.weighting==='custom'){
    const w=new Map();if(s.weighting==='custom')for(const line of s.customWeights.trim().split(/\r?\n/)){if(/^\s*(n|order)\b/i.test(line))continue;const [n,v]=line.trim().split(/[;,\s]+/).map(Number);if(!Number.isInteger(n)||!Number.isFinite(v)||v<=0||w.has(n))throw Error('Custom weights need unique order,positive_inverse_variance rows.');w.set(n,v);}
    orders.forEach((n,i)=>{if(s.weighting==='custom'&&!w.has(n))throw Error(`Missing custom inverse-variance weight for order ${n}.`);C[i][i]=1/(w.get(n)||1);});absoluteScale=s.ratioSigma**2;
  }else{
    const logs=mu.slice(0,max+1).map((v,j)=>j<=s.exactThrough?-Infinity:s.weighting==='sigma'?Math.log((data.sigma||[])[j]||0)-j*Math.log(s.E0):Math.log(s.A)+s.beta*(Math.log(Number(v))-j*Math.log(s.E0))+s.alpha*Math.log(j));
    if(s.weighting==='sigma'&&(!data.sigma||data.sigma.length<=max))throw Error('This source has no supplied raw-moment sigma array. Import a table with a third column.');
    const top=Math.max(...logs);if(!Number.isFinite(top))throw Error('At least one raw-moment error must be positive.');
    const binom=(n,j)=>{if(j>n)return 0;let v=1;for(let k=1;k<=j;k++)v=v*(n-k+1)/k;return v;};
    const B=orders.map((n,i)=>mu.slice(0,max+1).map((_,j)=>((j%2?-1:1)*((j<n?binom(n-1,j):0)-F[i]*binom(n,j))/h[n])*Math.exp(logs[j]-top)));
    for(let i=0;i<m;i++)for(let j=0;j<m;j++)C[i][j]=B[i].reduce((sum,v,k)=>sum+v*B[j][k],0);
    absoluteScale=Math.exp(2*top);rawSigma=logs.map((v,j)=>Math.exp(v+j*Math.log(s.E0))||0);
  }
  if(s.correlation==='diagonal')C=C.map((r,i)=>r.map((v,j)=>i===j?v:0));
  if(C.some((r,i)=>!(r[i]>0&&Number.isFinite(r[i]))))throw Error('Every fitted ratio needs a positive finite variance. Move the fit window above the exact moments or supply positive errors.');
  const scale=Math.max(...C.map((r,i)=>r[i]));if(!(scale>0&&Number.isFinite(scale)))throw Error('Invalid propagated ratio variances.');C=C.map(r=>r.map(v=>v/scale));absoluteScale*=scale;
  let W;let clipped=false;
  if(s.correlation==='full'&&['profile','sigma'].includes(s.weighting)){
    const{values,vectors}=eigh(C.flat(),m),floor=Math.max(...values)*s.floor;clipped=values.some(v=>v<floor);W=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>vectors[j*m+i]/Math.sqrt(Math.max(floor,values[i]))));
    if(clipped)warnings.push('Correlated ratio covariance was ill-conditioned; the configured eigenvalue floor was applied.');
  }else W=C.map((r,i)=>r.map((_,j)=>i===j?1/Math.sqrt(C[i][i]):0));
  const X=orders.map(n=>Array.from({length:p},(_,j)=>(10/n)**j)),A=W.map(r=>Array.from({length:p},(_,j)=>r.reduce((sum,v,k)=>sum+v*X[k][j],0))),y=W.map(r=>r.reduce((sum,v,k)=>sum+v*F[k],0));
  let{coefficients:beta,covariance:cov}=qr(A,y),atBound=beta[0]<1;
  if(atBound){const fit=qr(A.map(r=>r.slice(1)),y.map((v,i)=>v-A[i][0]));beta=[1,...fit.coefficients];cov=Array.from({length:p},(_,i)=>Array.from({length:p},(_,j)=>i&&j?fit.covariance[i-1][j-1]:0));warnings.push('The fitted gap reached zero. A symmetric positive-gap confidence interval is not reported at this constraint.');}
  const predicted=X.map(r=>r.reduce((sum,v,j)=>sum+v*beta[j],0)),residuals=F.map((v,i)=>v-predicted[i]),wr=W.map(r=>r.reduce((sum,v,j)=>sum+v*residuals[j],0)),df=m-(atBound?p-1:p),sse=wr.reduce((sum,v)=>sum+v*v,0),variance=s.covariance==='absolute'?absoluteScale:sse/df;
  if(!(variance>0&&Number.isFinite(variance)))throw Error('Fit variance is zero or nonfinite. Check the uncertainty scale and source.');cov=cov.map(r=>r.map(v=>v*variance));
  const critical=quantile(s.confidence,s.distribution,df),a0=beta[0],gapRatio=1-1/a0,energyGap=s.E0*gapRatio,omega=Math.sqrt(energyGap/s.mass),se0=Math.sqrt(Math.max(0,cov[0][0])),ratioHalf=atBound?null:critical*se0/a0**2,omegaHalf=atBound?null:s.E0*ratioHalf/(2*s.mass*omega),coefficients=beta.map((v,j)=>v*10**j);
  const exponent=coefficients[1]/a0-1,grad=[-10*beta[1]/a0**2,10/a0,...new Array(Math.max(0,p-2)).fill(0)],exponentVar=grad.reduce((sum,v,i)=>sum+v*grad.reduce((ss,u,j)=>ss+u*cov[i][j],0),0);
  const curve=Array.from({length:121},(_,i)=>{const x=i*(1/s.min)/120,basis=Array.from({length:p},(_,j)=>(10*x)**j),value=basis.reduce((sum,v,j)=>sum+v*beta[j],0),v=basis.reduce((sum,a,i)=>sum+a*basis.reduce((ss,b,j)=>ss+b*cov[i][j],0),0),half=critical*Math.sqrt(Math.max(0,v));return{x,value,lower:value-half,upper:value+half};});
  if(h.some((v,n)=>v>1+1e-8||n>0&&v>h[n-1]*(1+1e-8)))warnings.push('Shifted moments are not a decreasing sequence in [0,1]; verify the imported moment precision and claimed upper bound.');
  const weights=C.map((r,i)=>1/r[i]),wmax=Math.max(...weights),ratios=orders.map((n,i)=>({n,x:1/n,F:F[i],fit:predicted[i],residual:residuals[i],weight:weights[i]/wmax,sigma:Math.sqrt(C[i][i]*absoluteScale)}));
  if(data.safeOrder===undefined)warnings.push('Imported data: boundary independence and the spectral upper bound are user-supplied assumptions.');
  if(s.source==='reference'&&s.weighting==='profile'&&s.A===2.65e-7&&s.beta===.55&&s.alpha===-2)warnings.push('Default raw-moment error profile of Sela, Cheng and Sun (2026): σⱼ = 2.65×10⁻⁷ E₀ʲ (μⱼ/E₀ʲ)^0.55 j⁻², σ₀ = 0. The interval is conditional on this profile and on the fit model; it does not bound finite-order extrapolation bias.');
  return{settings:s,source:{...data,mu},mu:mu.slice(0,max+1),h,rawSigma,ratios,curve,coefficients,covariance:cov,summary:{gapRatio,energyGap,omega,ratioHalf,omegaHalf,exponent,exponentHalf:critical*Math.sqrt(Math.max(0,exponentVar)),a0,df,ratioRMSE:Math.hypot(...residuals)/Math.sqrt(m),reducedChiSquared:absoluteScale?sse/(absoluteScale*df):null,atBound,clipped},warnings};
}
function safety(g,site){const nn=g.z.map(()=>[]);for(const[i,j]of g.edges){nn[i].push(j);nn[j].push(i);}const dist=new Array(nn.length).fill(Infinity),queue=[site];dist[site]=0;for(let k=0;k<queue.length;k++)for(const j of nn[queue[k]])if(!Number.isFinite(dist[j])){dist[j]=dist[queue[k]]+1;queue.push(j);}return 2*Math.min(...dist.filter((_,i)=>g.degrees[i]<g.q));}
export function currentMoments(r,s){
  const site=s.site;if(!Number.isInteger(site)||site<0||site>=r.patch.z.length||r.config.boundary==='clamped'&&r.patch.boundary[site])throw Error('Select an existing, unclamped probe site.');
  const weights=r.eigenvectors.map(v=>v.slice(r.dim*site,r.dim*(site+1)).reduce((a,b)=>a+b*b,0)/r.dim),E=r.values.map(v=>Math.max(0,v*r.config.mass));if(s.E0<Math.max(...E))throw Error('E0 must cover the current patch stiffness spectrum (m ω²).');
  const mu=[],h=[];for(let n=0;n<=s.max;n++){mu.push(String(weights.reduce((a,w,i)=>a+w*E[i]**n,0)));h.push(weights.reduce((a,w,i)=>a+w*(1-E[i]/s.E0)**n,0));}mu[0]='1';h[0]=1;
  const safeOrder=r.config.eta===0&&r.config.boundary==='free'?safety(r.patch,site):0;
  return{mu,h,E0:s.E0,sites:r.patch.z.length,upperBound:r.config.eta===0?(r.dim===1?2:1)*r.config.q*r.config.k:undefined,mass:r.config.mass,p:r.config.p,q:r.config.q,safeOrder,provenance:`Current finite patch: ${r.patch.z.length} sites, probe ${site}, ${r.config.center??'vertex'}-centered, η=${r.config.eta}, ${r.config.boundary}.`,warnings:r.config.eta||r.config.boundary!=='free'?['Angular or clamped patch: no bulk-safe moment order is established here.']:[]};
}
export function generatedMoments(s,progress=()=>{}){
  const eta=s.eta??0;
  if(!Number.isInteger(s.layers)||s.layers<1||s.layers>10||!Number.isInteger(s.p)||s.p<3||s.p>12||!Number.isInteger(s.q)||s.q<3||s.q>14||!Number.isFinite(s.k)||s.k<=0||!Number.isFinite(eta)||eta<0||eta>100)throw Error('Choose valid generation parameters (p 3–12, q 3–14, positive k, 0 ≤ eta ≤ 100, layers 1–10).');
  if(!eta&&s.E0<s.q*s.k)throw Error(`Use E0 ≥ q k = ${s.q*s.k} for the guaranteed central-force bound.`);
  progress('Growing the sparse moment patch…');const g=makePatch(s.p,s.q,s.layers,'ball',30000,s.center,false),n=2*g.z.length,site=s.site;
  if(!Number.isInteger(site)||site<0||site>=g.z.length)throw Error('Invalid probe site for the generated patch.');
  // Sparse rows of K = k C^T C + eta k a^2 A^T A (raw stiffness, E = m omega^2).
  const rows=constraintRows(g,{model:'vector',k:s.k,mass:1,angles:eta?'all':'none',betaBoundary:1,disorder:0}).rows.map(r=>({cols:r.entries.map(e=>e[0]),v:r.entries.map(e=>e[1]),w:r.kind==='bond'?r.weight:r.weight*eta}));
  function action(v,width=2){const w=new Float64Array(n*width);for(const b of rows)for(let col=0;col<width;col++){let t=0;for(let j=0;j<b.v.length;j++)t+=b.v[j]*v[width*b.cols[j]+col];t*=b.w;for(let j=0;j<b.v.length;j++)w[width*b.cols[j]+col]+=b.v[j]*t;}return w;}
  // With angular springs no closed-form bound is used: estimate the top of the spectrum by power iteration.
  let upperBound=s.q*s.k;
  if(eta){progress('Estimating the spectral upper bound…');let x=new Float64Array(n);for(let i=0;i<n;i++)x[i]=Math.sin(12.9898*(i+1))+.37;let lam=0;for(let it=0;it<60;it++){const y=action(x,1);let nn=0,xy=0,xx=0;for(let i=0;i<n;i++){nn+=y[i]*y[i];xy+=x[i]*y[i];xx+=x[i]*x[i];}lam=xy/xx;const f=1/Math.sqrt(nn);for(let i=0;i<n;i++)x[i]=y[i]*f;}upperBound=lam;if(s.E0<lam)throw Error(`E0 must exceed the estimated spectral maximum ${lam.toPrecision(6)} of this angular patch.`);}
  let v=new Float64Array(n*2),w=new Float64Array(n*2);v[4*site]=w[4*site]=1;v[4*site+3]=w[4*site+3]=1;const mu=['1'],h=[1];
  for(let order=1;order<=s.max;order++){progress(`Local moments ${order} / ${s.max} · ${g.z.length} sites`);v=action(v);const Kw=action(w);for(let j=0;j<w.length;j++)w[j]-=Kw[j]/s.E0;mu.push(String((v[4*site]+v[4*site+3])/2));h.push((w[4*site]+w[4*site+3])/2);}
  // Missing angular diagonals can start one shell inside the deficient boundary: use 2(d-1) when eta > 0.
  const safeOrder=Math.max(0,safety(g,site)-(eta?2:0));
  return{mu,h,E0:s.E0,p:s.p,q:s.q,mass:s.mass,eta,safeOrder,upperBound,sites:g.z.length,provenance:`Generated {${s.p},${s.q}} ${eta?`angular (η=${eta})`:'central-force'} patch: ${g.z.length} sites, ${s.layers} graph layers, probe ${site}, ${s.center}-centered.`,warnings:['Sparse generation verifies local geometry and degrees; exhaustive pairwise crossing checks are omitted above the interactive plot size.',...(eta?['Angular patch: E0 was checked against a power-iteration estimate of the spectral maximum, not a rigorous bound.']:[])]};
}
export function momentAnalysis(settings,current,progress){const s={...MOMENT_DEFAULTS,...settings};validateMomentSettings(s);let data;if(s.source==='reference')data={...BULK37,upperBound:7};else if(s.source==='current'){if(!current)throw Error('Calculate a finite patch first.');data=currentMoments(current,s);}else if(s.source==='generated')data=generatedMoments(s,progress);else data={...parseMomentTable(s.customMoments),provenance:'User-imported raw moments.'};return fitMoments(data,s);}
