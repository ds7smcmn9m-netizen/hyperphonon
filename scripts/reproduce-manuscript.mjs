// Recompute every number quoted in the manuscript with the site's own modules.
//   node scripts/reproduce-manuscript.mjs            full run (about 15 minutes)
//   node scripts/reproduce-manuscript.mjs --quick    skips patches above 500 sites
// Results are written to results/manuscript.json and results/*.csv.
import fs from 'node:fs';
import path from 'node:path';
import {fileURLToPath} from 'node:url';
import {makePatch,matrix,eighRows,VERSION} from '../js/physics.js';
import {betaSweep,rigidityCounts,sensitivity,disorderEnsemble,thresholdCounts,liftedCount} from '../js/control.js';
import {generatedMoments,fitMoments,MOMENT_DEFAULTS} from '../js/moments.js';
import {csv} from '../js/export.js';
const root=path.join(path.dirname(fileURLToPath(import.meta.url)),'..','results'),quick=process.argv.includes('--quick'),BIG=40000;
fs.mkdirSync(root,{recursive:true});
const base={convention:'faces',model:'vector',boundary:'free',k:1,mass:1,eta:1e-4,betaBoundary:1,angles:'all',disorder:0,seed:1,bins:40,radialBins:12,tolerance:1e-9};
const out={version:VERSION,date:new Date().toISOString(),quick},t0=Date.now(),log=s=>console.log(`[${((Date.now()-t0)/1000).toFixed(0).padStart(4)} s] ${s}`);
const save=(name,rows)=>fs.writeFileSync(path.join(root,name),csv(rows));
const allow=n=>!quick||n<=500;

// 1. Patch sizes
out.sizes=[];
for(const[p,q,center,layers,convention]of[[7,3,'vertex',[1,2,3,4,5,6,7,8],'faces'],[7,3,'face',[1,2,3,4,5],'faces'],[3,7,'vertex',[2,3,4,5],'ball'],[3,7,'face',[2,3,4,5],'ball'],[8,3,'vertex',[2],'faces'],[8,3,'face',[2],'faces'],[6,3,'vertex',[5,8,14,20],'faces'],[6,3,'face',[6,11],'faces']])
  for(const L of layers){const g=makePatch(p,q,L,convention,BIG,center,false);out.sizes.push({p,q,center,layers:L,sites:g.z.length,bonds:g.edges.length,outerShell:g.boundary.filter(Boolean).length,outerFraction:g.boundary.filter(Boolean).length/g.z.length,mechanisms:p===3?0:liftedCount(g)});}
save('patch-sizes.csv',[Object.keys(out.sizes[0]),...out.sizes.map(Object.values)]);log(`sizes: ${out.sizes.length} patches`);

// 2. Boundary sweeps: hyperbolic {7,3}, {8,3} and the Euclidean control {6,3}
const betas=[.5,1,1.25,1.5,2,3];out.sweeps=[];const flowRows=[['p','q','center','layers','beta','lifted_rank','omega','boundary_angle_energy_fraction','outer_shell_weight']];
for(const[p,q,center,L]of[[7,3,'vertex',3],[7,3,'face',3],[7,3,'vertex',4],[7,3,'face',4],[7,3,'vertex',5],[8,3,'vertex',2],[8,3,'face',2],[6,3,'vertex',5],[6,3,'face',6],[6,3,'vertex',8],[6,3,'face',11],[6,3,'vertex',14]]){
  const sites=out.sizes.find(s=>s.p===p&&s.q===q&&s.center===center&&s.layers===L).sites;if(!allow(sites))continue;
  const r=betaSweep({...base,p,q,center,layers:L},betas,{maxSites:BIG});
  out.sweeps.push({p,q,center,layers:L,sites:r.sites,bonds:r.edges,lifted:r.lifted,boundaryFraction:r.boundaryFraction,rows:r.rows});
  if(sites<=1321)for(const f of r.flow)f.omega.forEach((w,k)=>flowRows.push([p,q,center,L,f.beta,k,w,f.fb[k],f.bw[k]]));
  log(`sweep {${p},${q}} ${center} L${L} N=${r.sites}: upper-window weight ${r.rows.map(x=>(100*x.upperWeight).toFixed(2)).join(' / ')} %`);
}
save('boundary-sweeps.csv',[['p','q','center','layers','sites','lifted',...Object.keys(out.sweeps[0].rows[0])],...out.sweeps.flatMap(s=>s.rows.map(r=>[s.p,s.q,s.center,s.layers,s.sites,s.lifted,...Object.values(r)]))]);
save('spectral-flow.csv',flowRows);

// 3. Selective angular reinforcement
out.rigidity=[];
for(const[center,L]of[['vertex',3],['face',3],['vertex',4],['face',4]]){const r=rigidityCounts({...base,p:7,q:3,center,layers:L},{maxSites:BIG});if(!allow(r.sites))continue;out.rigidity.push({center,layers:L,sites:r.sites,thresholds:r.thresholds,rows:r.rows});log(`rigidity ${center} L${L}: ${r.rows.map(x=>`${x.set}=${x.zeroModes.join('/')}`).join(', ')}`);}
save('rigidity.csv',[['center','layers','sites','retained_angles','angle_rows','zero_modes_1e-14','zero_modes_1e-13','zero_modes_1e-12'],...out.rigidity.flatMap(r=>r.rows.map(x=>[r.center,r.layers,r.sites,x.set,x.angleRows,...x.zeroModes]))]);

// 4. Sensitivity over the complete lifted sector
out.sensitivity=[];const sensRows=[['center','h','first_mode','multiplet_size','omega','outer_shell_weight','half_energy_fraction','finite_difference','absolute_error']];
for(const center of['vertex','face'])for(const h of[1e-2,1e-3,3e-4]){const r=sensitivity({...base,p:7,q:3,center,layers:3},{h});out.sensitivity.push({center,h,sites:r.sites,modes:r.modes,multiplets:r.multiplets,maxError:r.maxError,energyRange:[Math.min(...r.rows.map(x=>2*x.predicted)),Math.max(...r.rows.map(x=>2*x.predicted))]});if(h===3e-4)for(const x of r.rows)sensRows.push([center,h,x.first,x.size,x.omega,x.boundaryWeight,x.predicted,x.finiteDifference,x.error]);log(`sensitivity ${center} h=${h}: max error ${r.maxError.toExponential(2)} over ${r.multiplets} multiplets`);}
save('sensitivity.csv',sensRows);

// 5. Weak-stiffness exponents
out.scaling=[];const etas=[1e-6,3e-6,1e-5,3e-5,1e-4,1e-3],slope=(x,y)=>{const mx=x.reduce((a,b)=>a+b)/x.length,my=y.reduce((a,b)=>a+b)/y.length;return x.reduce((s,v,i)=>s+(v-mx)*(y[i]-my),0)/x.reduce((s,v)=>s+(v-mx)**2,0);};
for(const center of['vertex','face']){const g=makePatch(7,3,3,'faces',BIG,center,false),nl=liftedCount(g),rows=etas.map(eta=>{const{D,active}=matrix(g,{...base,eta}),v=eighRows(D,active.length).values.slice(3,3+nl).map(Math.sqrt);return[v[0],v[Math.floor((nl-1)/2)],v[nl-1]];});
  out.scaling.push({center,sites:g.z.length,etas,exponents:[0,1,2].map(k=>slope(etas.map(Math.log),rows.map(r=>Math.log(r[k]))))});log(`eta exponents ${center}: ${out.scaling.at(-1).exponents.map(x=>x.toFixed(5)).join(', ')}`);}

// 6. Bounded stiffness disorder
out.disorder=[];for(const center of['vertex','face']){const r=disorderEnsemble({...base,p:7,q:3,center,layers:3},{amplitude:.3,count:12,seed:1,betas:[.5,1,2]});out.disorder.push({center,sites:r.sites,amplitude:r.amplitude,count:r.count,summary:r.summary});log(`disorder ${center}: ${r.summary.map(x=>`β=${x.beta} ${(100*x.min).toFixed(2)}–${(100*x.max).toFixed(2)}%`).join('; ')}`);}

// 7. Local moments of {3,7} with angular springs, and interior-edge estimates
out.moments=[];const edgeRows=[['eta','weights','n_max','edge']];
for(const eta of[0,.001,.003,.01,.03,.1]){
  const d9=generatedMoments({...MOMENT_DEFAULTS,source:'generated',layers:9,max:16,eta}),d8=generatedMoments({...MOMENT_DEFAULTS,source:'generated',layers:8,max:16,eta});
  const agree=d9.h.findIndex((v,n)=>v!==d8.h[n]),fits={};
  for(const w of['profile','equal'])for(const max of[14,15,16]){fits[`${w}${max}`]=fitMoments(d9,{...MOMENT_DEFAULTS,source:'generated',weighting:w,max,eta}).summary.omega;edgeRows.push([eta,w,max,fits[`${w}${max}`]]);}
  out.moments.push({eta,sites:[d8.sites,d9.sites],identicalThroughOrder:agree<0?16:agree-1,spectralMaximum:d9.upperBound,fits,range:[Math.min(...Object.values(fits)),Math.max(...Object.values(fits))]});log(`moments eta=${eta}: profile n15 ${fits.profile15.toFixed(6)}, range ${out.moments.at(-1).range.map(x=>x.toFixed(5)).join('–')}`);
}
save('interior-edge.csv',edgeRows);

// 8. Finite {3,7} patches: softest modes and counts below fixed and fitted thresholds
out.triangular=[];
for(const center of['vertex','face'])for(const L of quick?[4]:[4,5])for(const m of out.moments.filter(x=>[0,.01,.1].includes(x.eta))){
  const th=[.795,Math.sqrt(.0836),m.fits.profile15,m.range[0],m.range[1]],r=thresholdCounts({...base,p:3,q:7,center,layers:L,convention:'ball',eta:m.eta},th,{maxSites:BIG});
  out.triangular.push({center,layers:L,sites:r.sites,eta:m.eta,softest:r.softest,zeroModes:r.zeroModes,spectralMaximum:r.lambdaMax,fixed:r.rows[0],energyCutoff:r.rows[1],fitted:r.rows[2],fittedLow:r.rows[3],fittedHigh:r.rows[4]});
  log(`{3,7} ${center} L${L} eta=${m.eta}: softest ${r.softest.toFixed(7)}, below 0.795 ${(100*r.rows[0].fraction).toFixed(2)}%, below fitted ${(100*r.rows[2].fraction).toFixed(2)}%`);
}
save('triangular-counts.csv',[['center','layers','sites','eta','softest','zero_modes','count_below_0.795','fraction','count_below_eps_0.0836','fraction','count_below_fitted','fraction','outer_shell_weight_below_fitted'],...out.triangular.map(r=>[r.center,r.layers,r.sites,r.eta,r.softest,r.zeroModes,r.fixed.count,r.fixed.fraction,r.energyCutoff.count,r.energyCutoff.fraction,r.fitted.count,r.fitted.fraction,r.fitted.boundaryWeight])]);

fs.writeFileSync(path.join(root,'manuscript.json'),JSON.stringify(out,null,1));log(`done · results in ${root}`);
