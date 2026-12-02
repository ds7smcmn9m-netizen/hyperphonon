// Angular-control analyses checked against an independent NumPy implementation
// (tests/independent-reference.json) that shares no code with this site.
import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {makePatch,calculate,matrix,eigh,eighRows,constraintRows,rng} from '../js/physics.js';
import {betaSweep,rigidityCounts,sensitivity,disorderEnsemble,frequencyWindows,multiplets,thresholdCounts,liftedCount} from '../js/control.js';
import {generatedMoments,fitMoments,MOMENT_DEFAULTS} from '../js/moments.js';
const ref=JSON.parse(fs.readFileSync(new URL('./independent-reference.json',import.meta.url)));
const base={p:7,q:3,layers:3,center:'vertex',convention:'faces',model:'vector',boundary:'free',k:1,mass:1,eta:1e-4,bins:40,radialBins:12,tolerance:1e-9};
const near=(a,b,t)=>assert.ok(Math.abs(a-b)<=t,`${a} != ${b} (tolerance ${t})`);
test('Row-layout eigensolver agrees with the column layout and is orthonormal',()=>{
  const g=makePatch(7,3,2),{D,active}=matrix(g,{...base,layers:2}),n=active.length,a=eigh(D,n),b=eighRows(D,n);
  a.values.forEach((v,i)=>near(v,b.values[i],0));
  for(let k=0;k<n;k+=17){let s=0,r=0;for(let i=0;i<n;i++){s+=b.rows[k*n+i]**2;let t=0;for(let j=0;j<n;j++)t+=D[i*n+j]*b.rows[k*n+j];r+=(t-b.values[k]*b.rows[k*n+i])**2;}near(s,1,1e-12);assert.ok(Math.sqrt(r)<1e-11);for(let i=0;i<n;i++)near(a.vectors[i*n+k],b.rows[k*n+i],0);}
});
test('Boundary sweep of the 181-site {7,3} patch matches the independent reference',()=>{
  const r=ref.heptagon_vertex_L3,out=betaSweep({...base},[.5,1,2]);
  assert.equal(out.sites,r.sites);assert.equal(out.edges,r.edges);assert.equal(out.lifted,r.lifted);
  for(const row of out.rows){const x=r.sweep[row.beta===1?'1.0':row.beta===2?'2.0':'0.5'];
    near(row.upperWeight,x.up_bw,1e-8);near(row.lowerWeight,x.lo_bw,1e-8);near(row.softWeight,x.soft_bw,1e-8);near(row.omegaMin,x.om_min,1e-10);near(row.omegaTop,x.om_top,1e-10);near(row.omegaNext,x.om_next,1e-10);assert.equal(row.upperCount,x.n_up);assert.equal(row.zeroModes,3);}
  const one=out.rows[1],two=out.rows[2];near(one.omegaMin,r.omega[0],1e-10);near(one.softEnergy,r.soft_fb,1e-9);near(one.overlapUpper,1,1e-10);
  near(two.overlapUpper,r.overlaps_beta2_vs_1[0],1e-7);near(two.overlapLifted,r.overlaps_beta2_vs_1[1],1e-9);near(two.overlapSoft,r.overlaps_beta2_vs_1[2],1e-8);
});
test('Selective angular sets leave the reference numbers of zero modes',()=>{
  for(const[c,r]of[[{...base},ref.heptagon_vertex_L3],[{...base,center:'face'},ref.heptagon_face_L3]]){
    const out=rigidityCounts(c);for(const row of out.rows)if(r.nullities[row.set]!==undefined)assert.deepEqual(row.zeroModes,[r.nullities[row.set],r.nullities[row.set],r.nullities[row.set]],row.set);
    assert.equal(out.rows.find(x=>x.set==='none').zeroModes[0],out.maxwell);
  }
});
test('Removing angular sets in calculate() gives the same zero-mode counts',()=>{
  const r=ref.heptagon_vertex_L3.nullities;
  for(const set of['interior','boundary','none'])assert.equal(calculate({...base,eta:1,angles:set}).summary.zeroModes,r[set],set);
});
test('Sensitivity equals half the boundary-angle energy fraction on every multiplet',()=>{
  const out=sensitivity({...base},{h:3e-4});assert.equal(out.modes,131);assert.equal(out.multiplets,ref.heptagon_vertex_L3.multiplets);assert.ok(out.maxError<5e-7);near(out.maxError,ref.heptagon_vertex_L3['sens_maxerr_h3e-4'],2e-8);
  assert.equal(sensitivity({...base,center:'face'}).multiplets,ref.heptagon_face_L3.multiplets);
});
test('Mode energy shares sum to one and reproduce the eigenvalue',()=>{
  const r=calculate({...base,layers:2,betaBoundary:1.7});
  for(const m of r.modes.filter(x=>!x.zero))near(m.bondEnergy+m.interiorAngleEnergy+m.boundaryAngleEnergy,1,1e-12);
  const {rows}=matrix(r.patch,r.config),u=r.eigenvectors[40];let e=0;for(const row of rows){let s=0;for(const[c,x]of row.entries)s+=x*u[c];e+=row.weight*s*s;}near(e,r.values[40],1e-13);
});
test('Disorder is reproducible, bounded, and leaves three rigid motions',()=>{
  const a=disorderEnsemble({...base},{count:3,betas:[2]}),b=disorderEnsemble({...base},{count:3,betas:[2]});
  assert.deepEqual(a.rows.map(x=>x.upperWeight),b.rows.map(x=>x.upperWeight));assert.ok(a.rows.every(x=>x.zeroModes===3&&x.upperWeight>.95&&x.upperWeight<.99));
  assert.notEqual(a.rows[0].upperWeight,a.rows[1].upperWeight);const next=rng(7);for(let i=0;i<1000;i++){const x=next();assert.ok(x>=0&&x<1);}
  const g=makePatch(7,3,2),plain=constraintRows(g,{...base}).rows.filter(x=>x.kind==='boundary'),rough=constraintRows(g,{...base,disorder:.3,seed:5}).rows.filter(x=>x.kind==='boundary');
  rough.forEach((x,i)=>{const f=x.weight/plain[i].weight;assert.ok(f>=.7&&f<=1.3);});
});
test('Honeycomb {6,3}: Euclidean control patches match the independent reference',()=>{
  for(const r of ref.honeycomb.filter(x=>x.N<500)){
    const c={...base,p:6,q:3,layers:r.L,center:r.center},out=betaSweep(c,[.5,1,2]);
    assert.equal(out.sites,r.N);assert.equal(out.edges,r.E);assert.equal(out.lifted,r.nl);near(out.boundaryFraction,r.bfrac,1e-12);
    for(const row of out.rows){const x=r.sweep[row.beta===1?'1.0':row.beta===2?'2.0':'0.5'];near(row.upperWeight,x.up_bw,1e-7);near(row.softWeight,x.soft_bw,1e-7);near(row.softEnergy,x.soft_fb,1e-8);near(row.omegaTop,x.om_top,1e-9);near(row.omegaNext,x.om_next,1e-9);assert.equal(row.boundaryDominated,x.n_fb_gt_half);}
  }
  const g=makePatch(6,3,3);assert.equal(g.flat,true);assert.equal(g.a,1);assert.ok(g.edgeError<1e-12);assert.equal(calculate({...base,p:6,q:3}).summary.zeroModes,3);
});
test('Triangular {3,7} threshold counts keep the two cutoffs distinct',()=>{
  const r=ref.triangle_vertex_L5,c={...base,p:3,q:7,layers:4,convention:'ball',eta:0},small=thresholdCounts(c,[.795,Math.sqrt(.0836)]);
  assert.equal(small.sites,232);assert.equal(small.zeroModes,3);assert.deepEqual(small.rows.map(x=>x.count),[70,27]);assert.ok(r.sites===617);
});
test('Angular local moments reproduce the independent edge estimates',()=>{
  for(const eta of[0,.01]){const d=generatedMoments({...MOMENT_DEFAULTS,source:'generated',layers:9,max:16,eta}),want=ref.moment_edges[eta===0?'0.0':'0.01'];
    assert.equal(d.sites,29261);assert.equal(d.safeOrder,eta?16:18);
    for(const w of['profile','equal'])for(const max of[14,15,16])near(fitMoments(d,{...MOMENT_DEFAULTS,source:'generated',weighting:w,max,eta}).summary.omega,want[`${w}${max}`],2e-6);}
});
test('Window helpers complete multiplets and count lifted modes',()=>{
  const v=[0,0,0,1,1,2,3,4,5,5,6,7,8,9,9];assert.deepEqual(frequencyWindows(v,3,12,.1),{lower:[3,5],upper:[13,15]});assert.equal(multiplets(v,3,12).length,9);assert.equal(liftedCount(makePatch(7,3,5,'faces',2000,'vertex',false)),956);
});
