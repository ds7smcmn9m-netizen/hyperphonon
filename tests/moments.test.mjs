import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import{MOMENT_DEFAULTS,momentAnalysis,fitMoments,shiftedMoments,quantile,parseMomentTable}from'../js/moments.js';
import{BULK37}from'../js/moment-reference.js';
import{chengBands,chengPoint}from'../js/cheng.js';
import{calculate}from'../js/physics.js';
const near=(a,b,t=1e-9)=>assert.ok(Math.abs(a-b)<t,`${a} != ${b}`);
const py=JSON.parse(fs.readFileSync(new URL('../validation/fit-sensitivity/rounded-compatible-settings.json',import.meta.url)));
const base={p:3,q:7,layers:3,convention:'faces',center:'face',model:'vector',boundary:'free',k:1,mass:1,eta:0,bins:40,radialBins:12,tolerance:1e-9};
test('Default browser moment fit matches the independent Python calibration',()=>{
 const r=momentAnalysis(MOMENT_DEFAULTS);near(r.summary.omega,py.omega,1e-10);near(r.summary.omegaHalf,py.omega_ci99_half,1e-10);near(r.summary.gapRatio,py.gap_over_E0,1e-11);assert.ok(r.warnings.some(x=>x.includes('Sela, Cheng and Sun')));
});
test('BigInt shifted transform preserves the 80-digit input and agrees with saved recurrence',()=>{
 const h=shiftedMoments(BULK37.mu,9.1984,16),lines=fs.readFileSync(new URL('../validation/results/local-moments.csv',import.meta.url),'utf8').trim().split(/\r?\n/).slice(1).map(x=>x.split(','));
 for(const row of lines.filter(x=>x[0]==='vertex'&&x[1]==='8'&&+x[2]<=16))near(h[+row[2]],+row[4],2e-14);
});
test('Normal and Student quantiles agree with SciPy reference values',()=>{near(quantile(99,'normal'),2.5758293035489004,1e-8);near(quantile(99,'student',5),4.032142983557536,1e-10);near(quantile(95,'student',10),2.2281388519649385,1e-10);});
test('Absolute error scale changes the interval, retaining the fitted coefficients',()=>{const a=momentAnalysis(MOMENT_DEFAULTS),b=momentAnalysis({...MOMENT_DEFAULTS,A:5.3e-7});near(a.summary.omega,b.summary.omega,1e-12);near(b.summary.omegaHalf,2*a.summary.omegaHalf,1e-12);});
test('Residual covariance and Student convention remain separate from the default',()=>{
 const r=momentAnalysis({...MOMENT_DEFAULTS,covariance:'residual',distribution:'student'});near(r.summary.omega,py.omega,1e-10);assert.ok(r.summary.omegaHalf>.007);
 const eq=momentAnalysis({...MOMENT_DEFAULTS,weighting:'equal',covariance:'residual',distribution:'student'});near(eq.summary.omega,.7899231430681364,1e-10);
});
test('Sparse generated eight-layer moments agree with the validated bulk reference',()=>{
 const r=momentAnalysis({...MOMENT_DEFAULTS,source:'generated'});assert.equal(r.source.sites,11173);assert.equal(r.source.safeOrder,16);near(r.summary.omega,py.omega,1e-9);near(r.summary.omegaHalf,py.omega_ci99_half,1e-9);
});
test('Current finite-patch trace is normalized and reports boundary contamination',()=>{
 const patch=calculate(base),r=momentAnalysis({...MOMENT_DEFAULTS,source:'current'},patch);near(+r.mu[0],1);assert.equal(r.source.safeOrder,6);assert.ok(r.warnings.some(x=>x.includes('boundary-independent limit')));
 const ang=momentAnalysis({...MOMENT_DEFAULTS,source:'current'},calculate({...base,eta:.0001}));assert.equal(ang.source.safeOrder,0);
});
test('Raw moment CSV/JSON imports validate order, zeroth normalization and sigmas',()=>{
 const csv=BULK37.mu.map((v,i)=>`${i},${v},${i?1e-5:0}`).join('\n');assert.equal(parseMomentTable(csv).mu.length,17);assert.equal(parseMomentTable(JSON.stringify({mu:BULK37.mu})).mu[0],'1');assert.throws(()=>parseMomentTable('0,2\n1,3\n2,4\n3,5'),/μ0/);assert.throws(()=>parseMomentTable('0,1\n2,4'),/consecutive/);
});
test('Custom positive ratio weights and full covariance are explicit analysis options',()=>{
 const a=momentAnalysis(MOMENT_DEFAULTS),customWeights=a.ratios.map(r=>`${r.n},${r.weight}`).join('\n'),b=momentAnalysis({...MOMENT_DEFAULTS,weighting:'custom',customWeights,ratioSigma:1e-5});near(a.summary.omega,b.summary.omega,1e-10);
 const c=momentAnalysis({...MOMENT_DEFAULTS,correlation:'full'});assert.ok(Number.isFinite(c.summary.omega));assert.ok(c.warnings.some(x=>x.includes('eigenvalue floor')));
});
test('Invalid fit windows, bounds, sources and unsupported orders fail explicitly',()=>{
 assert.throws(()=>momentAnalysis({...MOMENT_DEFAULTS,E0:6}),/at least 7/);assert.throws(()=>momentAnalysis({...MOMENT_DEFAULTS,min:14}),/fitted points/);assert.throws(()=>momentAnalysis({...MOMENT_DEFAULTS,max:20}),/only through 16/);assert.throws(()=>momentAnalysis({...MOMENT_DEFAULTS,source:'current'}),/Calculate/);assert.throws(()=>momentAnalysis({...MOMENT_DEFAULTS,weighting:'custom'}),/Custom weights/);
});
test('Cheng two published representation families agree with all archived NumPy band samples',()=>{
 const lines=fs.readFileSync(new URL('./cheng-reference.csv',import.meta.url),'utf8').trim().split(/\r?\n/).slice(1);let max=0;for(const row of lines){const[d,x,...omega]=row.split(',').map(Number),r=chengPoint(x,d);omega.filter(Number.isFinite).forEach((w,i)=>{if(i<2*d)max=Math.max(max,Math.abs(Math.sqrt(Math.max(0,r.eigenvalues[i]))-w));});assert.ok(r.relationError<1e-10);}assert.ok(max<1e-11,String(max));
});
test('Representation bands preserve k/m scaling and two/four band counts',()=>{const a=chengBands({samples:11}),b=chengBands({samples:11,k:9,mass:4});assert.equal(a.rows.length,22);for(let i=0;i<a.rows.length;i++){assert.equal(a.rows[i].frequencies.length,2*a.rows[i].dimension);a.rows[i].frequencies.forEach((v,j)=>near(b.rows[i].frequencies[j],1.5*v,1e-10));}assert.ok(a.relationError<1e-10);});
test('2022 finite mechanical lattice preset supports q=14 without changing other tilings',()=>{const r=calculate({...base,p:7,q:14,layers:1,center:'vertex'});assert.equal(r.summary.sites,71);assert.equal(r.summary.edges,84);assert.equal(r.summary.zeroModes,58);});

test('Analytic Maxwell shell counts agree with independent finite-patch reference counts',async()=>{
 const{maxwellCounts}=await import('../js/paper-reference.js');const a=maxwellCounts(7,3,2).at(-1),b=maxwellCounts(7,4,2).at(-1),c=maxwellCounts(8,8,2).at(-1);assert.equal(a.vertices,'61');assert.equal(a.edges,'75');assert.equal(b.vertices,'181');assert.equal(b.edges,'220');assert.equal(c.vertices,'1681');assert.equal(c.edges,'1968');const large=maxwellCounts(8,8,20).at(-1);assert.ok(BigInt(large.vertices)>2n**53n);assert.ok(large.lowerBound>0&&large.lowerBound<1);
});
