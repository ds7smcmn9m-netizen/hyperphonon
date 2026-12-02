import {createAnalysisUI} from './analysis-ui.js';
import {validateConfig,histogram,radialProfile,patchGeometry,CONFIG_DEFAULTS,MAX_SITES,VERSION} from './physics.js';
import {chart,lattice,diskPoint,diskVector,blend,COLORS,esc} from './plots.js';
import {csv,download,png,zip} from './export.js';
const $=id=>document.getElementById(id);
const fields=['p','q','layers','convention','center','model','k','mass','eta','betaBoundary','angles','disorder','seed','boundary','bins','radialBins','tolerance'];
const numeric=new Set(['p','q','layers','k','mass','eta','betaBoundary','disorder','seed','bins','radialBins','tolerance']);
let result=null,sweepResult=null,control={},worker=null,busy=false,selected=0,radialIndices=[],animation=null,animationStart=0;
const controlButtons=['run-control','run-rigidity','run-sensitivity','run-disorder'];
const figures={},datasets={};
let analysis=null;
const number=x=>typeof x==='number'?(Math.abs(x)>0&&Math.abs(x)<.001?x.toExponential(4):Number(x.toPrecision(6)).toString()):String(x);
const getConfig=()=>Object.fromEntries(fields.map(id=>[id,numeric.has(id)?Number($(id).value):$(id).value]));
function status(message,error=false){$('status').textContent=message;$('status').className=error?'error':busy?'busy':'';}
function controlReady(){return Boolean(result)&&result.config.model==='vector'&&result.config.boundary==='free';}
function setBusy(value){busy=value;$('run').disabled=value;$('run-sweep').disabled=value||!result||result.config.model==='scalar';for(const id of controlButtons)$(id).disabled=value||!controlReady();$('cancel').hidden=!value;}
function setConfig(c){c={...CONFIG_DEFAULTS,...c};for(const id of fields)if(c[id]!==undefined)$(id).value=c[id];$('eta').disabled=c.model==='scalar';document.body.dataset.stale=String(Boolean(result));}
function stopAnimation(){if(animation)cancelAnimationFrame(animation);animation=null;$('animate').textContent='Animate mode';}
function stopWorker(){if(worker)worker.terminate();worker=null;setBusy(false);}
function updateFigure(name,svg,rows){figures[name]=svg;$(`plot-${name}`).innerHTML=svg;if(rows)datasets[name]=rows;for(const b of document.querySelectorAll(`[data-plot="${name}"] button`))b.disabled=false;}
const view=()=>({projection:$('projection').value,style:$('lattice-style').value});
function titleSuffix(){const c=result.config;return `{${c.p},${c.q}} · ${c.center??'vertex'}-centered · L=${c.layers} · η=${number(c.eta)}${c.betaBoundary!==1?` · β=${number(c.betaBoundary)}`:''}${c.angles!=='all'?` · ${c.angles} angles`:''}${c.disorder?` · disorder ±${number(c.disorder)}`:''} · ${c.boundary}`;}
function stem(){if(!result)return 'hyperphonon';const c=result.config;return `hyperphonon-${c.p}-${c.q}-${c.center??'vertex'}-${c.model}-L${c.layers}-eta${c.eta}${c.betaBoundary!==1?`-beta${c.betaBoundary}`:''}${c.angles!=='all'?`-${c.angles}`:''}-${c.boundary}`;}
function diagnosticsRows(){return [['quantity','value'],['browser_version',VERSION],...Object.entries(result.config).map(([k,v])=>[`input_${k}`,v]),...Object.entries(result.summary)];}
function nodesRows(){const g=result.patch;return [['site','poincare_x','poincare_y','klein_x','klein_y','intrinsic_radius','construction_layer','degree','outer_shell','clamped'],...g.z.map((z,i)=>[i,...z,...(g.flat?z:diskPoint(z,'klein')),patchGeometry(g).radius(z),g.layers[i],g.degrees[i],Number(g.boundary[i]),Number(result.config.boundary==='clamped'&&g.boundary[i])])];}
function edgesRows(){return [['bond','site_i','site_j','intrinsic_length','radial_stiffness'],...result.patch.edges.map(([i,j],k)=>[k,i,j,result.patch.a,result.config.k])];}
function modeRows(){const u=result.eigenvectors[selected];return [['site','poincare_x','poincare_y','klein_x','klein_y','intrinsic_u_x_or_scalar','intrinsic_u_y','display_vector_x','display_vector_y','projection','weight','mode','omega','omega_squared'],...result.patch.z.map((z,i)=>{
  const v=[u[result.dim*i],result.dim===2?u[2*i+1]:0],flat=result.patch.flat,display=result.dim===2?(flat?v:diskVector(z,v,view().projection)):[0,0];
  return [i,...z,...(flat?z:diskPoint(z,'klein')),...v,...display,view().projection,v[0]**2+v[1]**2,selected,result.modes[selected].omega,result.modes[selected].lambda];
})];}
function eigenvectorCSV(){
  return csv([['site','component',...result.modes.map(m=>`mode_${m.index}`)],...Array.from({length:result.dim*result.patch.z.length},(_,i)=>[Math.floor(i/result.dim),result.dim===1?'scalar':i%2?'y':'x',...result.eigenvectors.map(v=>v[i])])]);
}
function renderSpectrum(){
  updateFigure('spectrum',chart({title:'Vibrational spectrum',subtitle:titleSuffix(),xLabel:'Sorted mode index (zero-based)',yLabel:'Frequency ω',series:[{points:result.modes.map(m=>({x:m.index,y:m.omega,mode:m.index,selected:m.index===selected,color:m.zero?COLORS.orange:COLORS.teal,label:`Mode ${m.index}: ω=${number(m.omega)}, ω²=${number(m.lambda)}`})),radius:2.8}]}),
    [['mode','omega_squared','omega','numerical_zero','unstable','ipr','participation_ratio','outer_shell_weight','bond_energy_fraction','interior_angle_energy_fraction','boundary_angle_energy_fraction'],...result.modes.map(m=>[m.index,m.lambda,m.omega,Number(m.zero),Number(m.unstable),m.ipr,m.participation,m.boundaryWeight,m.bondEnergy??'',m.interiorAngleEnergy??'',m.boundaryAngleEnergy??''])]);
}
function renderMode(){
  if(!result)return;stopAnimation();
  selected=Math.max(0,Math.min(result.modes.length-1,selected));$('mode-index').value=selected;$('mode-slider').value=selected;
  const m=result.modes[selected],info=[['Frequency ω',number(m.omega)],['Squared frequency ω²',number(m.lambda)],['IPR',number(m.ipr)],['Participation',number(m.participation)],['Outer-shell weight',`${number(100*m.boundaryWeight)}%`],...(result.dim===2&&m.boundaryAngleEnergy!==undefined&&!m.zero?[['Energy in boundary angles',`${number(100*m.boundaryAngleEnergy)}%`],['Energy in bonds',`${number(100*m.bondEnergy)}%`]]:[]),['Classification',m.unstable?'Unstable':m.zero?'Numerical zero':'Positive']];
  $('mode-info').innerHTML=info.map(([k,v])=>`<div><span>${esc(k)}</span><strong>${esc(v)}</strong></div>`).join('');
  updateFigure('mode',lattice(result,{...view(),mode:selected,arrowScale:Number($('arrow-scale').value)}),modeRows());
  $('animate').disabled=result.dim===1;$('animate').title=result.dim===1?'Scalar mode amplitudes are shown by color; arrows require vector displacements.':'';
  renderSpectrum();
}
function renderRadial(){
  const start=Number($('radial-start').value),end=Number($('radial-end').value);
  if(!Number.isInteger(start)||!Number.isInteger(end)||start<0||end>=result.modes.length||end<start)throw Error('Choose a valid, inclusive mode range for the radial average.');
  radialIndices=Array.from({length:end-start+1},(_,i)=>i+start);const rows=radialProfile(result,radialIndices);
  updateFigure('radial',chart({title:'Radial mode weight per site',subtitle:`Modes ${start}–${end} inclusive · ${titleSuffix()}`,xLabel:'Intrinsic radius r / curvature radius',yLabel:'Mean normalized weight / site',series:[{points:rows.filter(x=>x.sites).map(x=>({x:x.radius,y:x.meanWeight,label:`r=${number(x.radius)}; ${x.sites} sites; mean weight=${number(x.meanWeight)}`})),line:true}]}),
    [['radius_lower','radius_upper','radius_center','site_count','total_mean_mode_weight','mean_weight_per_site','first_mode','last_mode','mode_count'],...rows.map(x=>[x.lower,x.upper,x.radius,x.sites,x.totalWeight,x.meanWeight,start,end,radialIndices.length])]);
}
function renderSweep(){
  if(!sweepResult)return;
  const rows=sweepResult.rows,n=rows[0].frequencies.length;
  // Plot up to 70 evenly selected ranks; CSV always retains every mode.
  const ranks=[...new Set(Array.from({length:Math.min(70,n)},(_,i)=>Math.round(i*(n-1)/(Math.min(70,n)-1))))];
  const series=ranks.map((k,i)=>({points:rows.map(r=>({x:r.eta,y:r.frequencies[k]**2>result.config.tolerance?r.frequencies[k]:NaN})),line:true,dots:false,color:blend(i/Math.max(1,ranks.length-1)),opacity:.6,width:1}));
  updateFigure('sweep',chart({title:'Angular-stiffness dependence',subtitle:`${titleSuffix()} · ${ranks.length} of ${n} ranks shown`,xLabel:'Relative angular stiffness η',yLabel:'Frequency ω',xLog:true,yLog:true,series,legend:'All sorted ranks available in CSV'}),
    [['eta','mode','omega','omega_squared','numerical_zero'],...rows.flatMap(r=>r.frequencies.map((omega,k)=>[r.eta,k,omega,omega**2,Number(omega**2<=result.config.tolerance)]))]);
}
function renderAll(){
  analysis?.invalidateCurrent();
  const c=result.config,s=result.summary;
  $('result-title').textContent=`${c.model==='vector'?'Vector':'Scalar'} lattice {${c.p},${c.q}}`;
  $('result-subtitle').textContent=`${c.center??'vertex'}-centered · ${c.layers} ${c.convention==='faces'?'face':'graph'} layers · ${c.boundary} boundary · k = ${number(c.k)}, m = ${number(c.mass)}, η = ${number(c.eta)}`;
  const stats=[['Sites',s.sites],['Bonds',s.edges],['Numerical zero modes',s.zeroModes],['Lowest positive ω',number(s.omegaMin)]];
  control={};renderControl();
  $('stats').innerHTML=stats.map(([k,v])=>`<div><span>${esc(k)}</span><strong>${esc(v)}</strong></div>`).join('');
  renderGeometry();
  const hist=histogram(result);updateFigure('dos',chart({title:'Density of vibrational states',subtitle:titleSuffix(),xLabel:'Frequency ω',yLabel:'Normalized density g(ω)',bars:hist.map(h=>({...h,y:h.density}))}),
    [['frequency_lower','frequency_upper','frequency_center','mode_count','normalized_density'],...hist.map(h=>[h.lower,h.upper,h.center,h.count,h.density])]);
  updateFigure('ipr',chart({title:'Inverse participation ratio',subtitle:titleSuffix(),xLabel:'Frequency ω',yLabel:'IPR = Σᵢ wᵢ² (log scale)',yLog:true,yRange:[Math.min(1/result.patch.z.length,...result.modes.map(m=>m.ipr))*.9,1.05],legend:'Outer-shell weight: teal 0 → orange 1',series:[{points:result.modes.map(m=>({x:m.omega,y:m.ipr,mode:m.index,color:blend(m.boundaryWeight),label:`Mode ${m.index}; IPR=${number(m.ipr)}; outer weight=${number(m.boundaryWeight)}`})),radius:3}]}),
    [['mode','omega','ipr','participation_ratio','outer_shell_weight'],...result.modes.map(m=>[m.index,m.omega,m.ipr,m.participation,m.boundaryWeight])]);
  const cumulative=[];result.modes.forEach((m,i)=>{const prev=cumulative[cumulative.length-1];if(prev&&prev.omega===m.omega){prev.count=i+1;prev.fraction=(i+1)/result.modes.length;}else cumulative.push({omega:m.omega,count:i+1,fraction:(i+1)/result.modes.length});});
  updateFigure('idos',chart({title:'Integrated density of states',subtitle:titleSuffix(),xLabel:'Frequency ω',yLabel:'Fraction of modes ≤ ω',yRange:[0,1.04],step:true,series:[{points:[{x:0,y:0},...cumulative.map(x=>({x:x.omega,y:x.fraction}))],line:true,dots:false,width:2}]}),
    [['frequency','cumulative_mode_count','cumulative_fraction'],...cumulative.map(x=>[x.omega,x.count,x.fraction])]);
  const live=result.modes.filter(m=>!m.zero&&!m.unstable&&m.boundaryAngleEnergy!==undefined);
  if(result.dim===2&&live.length)updateFigure('energy',chart({title:'Boundary-angle energy versus boundary displacement',subtitle:titleSuffix(),xLabel:'Outer-shell displacement weight',yLabel:'Energy share in boundary-centered angles',xRange:[0,1.02],yRange:[0,1.04],legend:'Frequency rank: teal low → orange high',series:[{points:live.map((m,i)=>({x:m.boundaryWeight,y:m.boundaryAngleEnergy,mode:m.index,color:blend(i/Math.max(1,live.length-1)),label:`Mode ${m.index}; ω=${number(m.omega)}; boundary weight=${number(m.boundaryWeight)}; boundary-angle energy=${number(m.boundaryAngleEnergy)}`})),radius:2.6}]}),
    [['mode','omega','outer_shell_weight','bond_energy_fraction','interior_angle_energy_fraction','boundary_angle_energy_fraction'],...live.map(m=>[m.index,m.omega,m.boundaryWeight,m.bondEnergy,m.interiorAngleEnergy,m.boundaryAngleEnergy])]);
  else{delete figures.energy;delete datasets.energy;$('plot-energy').innerHTML='<div class="empty-plot">Strain-energy shares are defined for the vector model.</div>';for(const b of document.querySelectorAll('[data-plot="energy"] button'))b.disabled=true;}
  for(const id of ['mode-index','mode-slider','radial-start','radial-end'])$(id).max=result.modes.length-1;
  selected=result.modes.findIndex(m=>!m.zero&&!m.unstable);if(selected<0)selected=0;
  $('radial-start').value=selected;$('radial-end').value=Math.min(result.modes.length-1,selected+1);renderMode();renderRadial();
  const dr=diagnosticsRows();$('diagnostics-content').innerHTML=`<table>${dr.slice(1).map(([k,v])=>`<tr><td>${esc(k)}</td><td>${esc(typeof v==='number'?number(v):v)}</td></tr>`).join('')}</table>`;
  for(const id of ['download-all','save-results','run-sweep'])$(id).disabled=false;
  for(const id of controlButtons)$(id).disabled=!controlReady();
  $('run-sweep').disabled=c.model!=='vector';$('run-sweep').title=c.model==='scalar'?'Select the vector model to study angular stiffness.':'';
  if(sweepResult)renderSweep();
  else{delete figures.sweep;delete datasets.sweep;$('plot-sweep').innerHTML='<div class="empty-plot">Compare sorted eigenfrequencies as angular stiffness changes.</div>';for(const b of document.querySelectorAll('[data-plot="sweep"] button'))b.disabled=true;}
  document.body.dataset.stale=String(fields.some(k=>getConfig()[k]!==({...CONFIG_DEFAULTS,...result.config})[k]));
}
function clearFigure(name,text){delete figures[name];delete datasets[name];$(`plot-${name}`).innerHTML=`<div class="empty-plot">${esc(text)}</div>`;for(const b of document.querySelectorAll(`[data-plot="${name}"] button`))b.disabled=true;}
function renderControl(){
  const pct=x=>`${number(100*x)}%`,parts=[];
  if(control.sweep){
    const r=control.sweep,rows=r.rows;
    updateFigure('control',chart({title:'Outer-shell weight of the frequency windows',subtitle:`${titleSuffix()} · ${r.lifted} lifted modes · outer shell holds ${pct(r.boundaryFraction)} of the sites`,xLabel:'Boundary angular multiplier β',yLabel:'Mean outer-shell displacement weight',yRange:[0,1.04],legend:'Orange upper window · teal lower window · gray softest pair',series:[{points:rows.map(x=>({x:x.beta,y:x.upperWeight,label:`β=${number(x.beta)}; upper window ${pct(x.upperWeight)} (${x.upperCount} modes)`})),line:true,color:COLORS.orange,width:2,radius:4},{points:rows.map(x=>({x:x.beta,y:x.lowerWeight,label:`β=${number(x.beta)}; lower window ${pct(x.lowerWeight)}`})),line:true,width:2,radius:4},{points:rows.map(x=>({x:x.beta,y:x.softWeight,label:`β=${number(x.beta)}; softest pair ${pct(x.softWeight)}`})),line:true,color:'#8b9896',radius:3}]}),
      [Object.keys(rows[0]),...rows.map(x=>Object.values(x))]);
    const nl=r.lifted,ranks=[...new Set(Array.from({length:Math.min(90,nl)},(_,i)=>Math.round(i*(nl-1)/(Math.min(90,nl)-1||1))))];
    updateFigure('flow',chart({title:'Lifted modes versus boundary multiplier',subtitle:`${titleSuffix()} · ${ranks.length} of ${nl} ranks shown`,xLabel:'Boundary angular multiplier β',yLabel:'Frequency ω',legend:'Boundary-angle energy share: teal 0 → orange 1',series:[{points:r.flow.flatMap(f=>ranks.map(k=>({x:f.beta,y:f.omega[k],color:blend(f.fb[k]),label:`β=${number(f.beta)}; rank ${k}; ω=${number(f.omega[k])}; f_b=${number(f.fb[k])}`}))),radius:2.4}]}),
      [['beta','lifted_rank','omega','boundary_angle_energy_fraction','outer_shell_weight'],...r.flow.flatMap(f=>f.omega.map((w,k)=>[f.beta,k,w,f.fb[k],f.bw[k]]))]);
    const a=rows[0],b=rows[rows.length-1];parts.push(`<p><strong>Boundary sweep.</strong> Upper-window outer-shell weight ${pct(a.upperWeight)} at β = ${number(a.beta)} and ${pct(b.upperWeight)} at β = ${number(b.beta)}; softest frequency changes by ${number(100*(b.omegaMin/a.omegaMin-1))}%. Overlap of the last upper window with the reference upper window ${pct(b.overlapUpper)}, with the whole reference lifted group ${pct(b.overlapLifted)}.</p>`);
  }else{clearFigure('control','Outer-shell weight of the lowest and highest tenths of the lifted group as the boundary angular stiffness changes.');clearFigure('flow','Run the boundary sweep to see how the lifted modes move with β.');}
  if(control.rigidity){
    const r=control.rigidity;datasets.rigidity=[['retained_angles','constraint_rows','angle_rows',...r.thresholds.map(t=>`zero_modes_rel_threshold_${t}`),'smallest_positive_gram_eigenvalue'],...r.rows.map(x=>[x.set,x.rows,x.angleRows,...x.zeroModes,x.smallestPositive])];
    parts.push(`<p><strong>Zero modes, rigid motions included</strong> (${r.sites} sites, ${r.edges} bonds, 2N − E = ${r.maxwell}).</p><table><tr><th>Retained angular springs</th><th>Angle rows</th><th>Zero modes</th></tr>${r.rows.map(x=>`<tr><td>${esc(x.set)}</td><td>${x.angleRows}</td><td>${new Set(x.zeroModes).size===1?x.zeroModes[0]:esc(x.zeroModes.join(' / '))}</td></tr>`).join('')}</table>`);
  }else delete datasets.rigidity;
  if(control.sensitivity){
    const r=control.sensitivity,hi=Math.max(.05,...r.rows.map(x=>x.predicted))*1.05;
    updateFigure('sensitivity',chart({title:'Frequency sensitivity to boundary stiffness',subtitle:`${titleSuffix()} · ${r.modes} lifted modes in ${r.multiplets} multiplets · h = ${number(r.h)}`,xLabel:'Half the boundary-angle energy fraction, f_b / 2',yLabel:'Centered difference of ln ω against ln β',xRange:[0,hi],yRange:[0,hi],legend:'Gray line: equality',series:[{points:[{x:0,y:0},{x:hi,y:hi}],line:true,dots:false,color:'#a2b4ac'},{points:r.rows.map(x=>({x:x.predicted,y:x.finiteDifference,color:blend(x.boundaryWeight),label:`ω=${number(x.omega)}; ${x.size} mode(s); predicted ${number(x.predicted)}; finite difference ${number(x.finiteDifference)}`})),radius:3}]}),
      [['first_mode','multiplet_size','omega','outer_shell_weight','predicted_half_energy_fraction','finite_difference','absolute_error'],...r.rows.map(x=>[x.first,x.size,x.omega,x.boundaryWeight,x.predicted,x.finiteDifference,x.error])]);
    parts.push(`<p><strong>Sensitivity.</strong> ${r.modes} lifted modes in ${r.multiplets} complete multiplets; largest |finite difference − f_b/2| = ${r.maxError.toExponential(2)} at h = ${number(r.h)}.</p>`);
  }else clearFigure('sensitivity','Finite-difference sensitivity against half the boundary-angle energy fraction, one point per complete multiplet.');
  if(control.disorder){
    const r=control.disorder;datasets.disorder=[['beta','pattern','seed','upper_window_outer_shell_weight','soft_pair_outer_shell_weight','omega_top','omega_next','spacing_above_group','zero_modes'],...r.rows.map(x=>[x.beta,x.pattern,x.seed,x.upperWeight,x.softWeight,x.omegaTop,x.omegaNext,x.spacing,x.zeroModes])];
    parts.push(`<p><strong>Disorder ±${number(r.amplitude)}, ${r.count} patterns.</strong></p><table><tr><th>β</th><th>Upper-window weight, range</th><th>Softest-pair weight, minimum</th><th>Smallest spacing above the group</th></tr>${r.summary.map(x=>`<tr><td>${number(x.beta)}</td><td>${pct(x.min)} – ${pct(x.max)}</td><td>${pct(x.softMin)}</td><td>${number(x.spacingMin)}</td></tr>`).join('')}</table>`);
  }else delete datasets.disorder;
  $('control-report').innerHTML=parts.join('')||'<p>Calculate a free vector lattice with angular springs, then run a check.</p>';
}
function renderGeometry(){
  if(!result)return;updateFigure('lattice',lattice(result,view()),nodesRows());
  $('geometry-note').textContent=`${result.config.center==='face'?'Open central polygon; no site at the origin.':'A lattice site forms the central junction.'} ${result.patch.flat?'Euclidean tiling drawn to scale; the projection control does not apply.':view().projection==='klein'?'Klein geodesics are straight; Euclidean angles are distorted.':'Poincaré geodesics are curved; local angles are preserved.'} ${view().style==='shells'?'Orange sites mark the outer construction shell.':'Blue lines show physical bonds only.'}`;
}
function runTask(type='calculate'){
  try{
    let config;
    if(type==='calculate'){if(!$('config-form').reportValidity())return;config=validateConfig(getConfig());}
    else{if(!result)throw Error('Calculate a lattice before starting this analysis.');config={...result.config};}
    const betas=$('control-betas').value.split(/[,;\s]+/).filter(Boolean).map(Number);
    const options={reference:Number($('control-reference').value),fraction:Number($('control-fraction').value),h:Number($('control-h').value),amplitude:Number($('control-amplitude').value),count:Number($('control-count').value),seed:config.seed,betas:[.5,1,2]};
    stopAnimation();stopWorker();setBusy(true);status('Starting calculation…');
    worker=new Worker(new URL('./worker.js',import.meta.url),{type:'module'});
    worker.onmessage=({data})=>{
      if(data.type==='progress'){status(data.message);return;}
      if(data.type==='error'){stopWorker();status(data.message,true);return;}
      stopWorker();
      if(data.task==='sweep'){sweepResult=data.result;renderSweep();status(`Sweep complete: ${sweepResult.steps} stiffness values. All modes are available in CSV.`);}
      else if(['betaSweep','rigidity','sensitivity','disorder'].includes(data.task)){control[data.task==='betaSweep'?'sweep':data.task]=data.result;renderControl();status(`Angular-control analysis complete: ${data.task==='betaSweep'?'boundary sweep':data.task}.`);}
      else{result=data.result;sweepResult=null;renderAll();status(`Complete: ${result.summary.sites} sites, ${result.summary.dof} modes. Residual ${result.summary.eigenResidual.toExponential(1)}.`);}
    };
    worker.onerror=event=>{stopWorker();status(event.message||'The calculation worker could not start. Serve this folder over HTTP or GitHub Pages.',true);};
    worker.postMessage({type,config,betas,options,min:Number($('sweep-min').value),max:Number($('sweep-max').value),steps:Number($('sweep-steps').value)});
  }catch(e){stopWorker();status(e.message,true);}
}

for(const area of document.querySelectorAll('.plot-actions'))for(const kind of ['png','svg','csv']){
  const b=document.createElement('button');b.textContent=kind.toUpperCase();b.disabled=true;b.title=`Download ${area.dataset.plot} as ${kind.toUpperCase()}`;
  b.addEventListener('click',async()=>{
    try{const name=area.dataset.plot;if(!figures[name])return;const prefix=['control','flow','sensitivity'].includes(name)?`${stem()}-angular`:name.startsWith('moment-')?'hyperphonon-moment-analysis':name.startsWith('cheng-')?'hyperphonon-cheng-2022':name==='paper-fraction'?'hyperphonon-paper-benchmark':stem();const suffix=['lattice','mode'].includes(name)?`-${view().projection}`:'';
      if(kind==='csv')download(csv(datasets[name]),`${prefix}-${name}${suffix}.csv`);
      else if(kind==='svg')download(figures[name],`${prefix}-${name}${suffix}.svg`,'image/svg+xml');
      else{b.disabled=true;const width=Number($('png-width').value),height=Number($('png-height').value),dpi=Number($('png-dpi').value);const blob=await png(figures[name],{width,height,dpi});download(blob,`${prefix}-${name}${suffix}-${width}x${height}-${dpi}dpi.png`);status(`Exported ${name}: ${width} × ${height} pixels at ${dpi} dpi.`);}
    }catch(e){status(e.message,true);}finally{b.disabled=false;}
  });area.append(b);
}
$('config-form').addEventListener('submit',e=>{e.preventDefault();runTask();});
$('cancel').onclick=()=>{stopWorker();status('Calculation cancelled.');};
$('run-sweep').onclick=()=>runTask('sweep');
$('run-control').onclick=()=>runTask('betaSweep');$('run-rigidity').onclick=()=>runTask('rigidity');$('run-sensitivity').onclick=()=>runTask('sensitivity');$('run-disorder').onclick=()=>runTask('disorder');
$('preset').onchange=()=>{
  const presets={cheng22:{p:7,q:14,layers:1,center:'vertex',eta:0,k:1,mass:1,boundary:'free',model:'vector',convention:'faces'},paper37:{p:3,q:7,layers:3,center:'face',eta:0,k:1,mass:1,boundary:'free',model:'vector',convention:'faces'},'triangle-face':{p:3,q:7,layers:3,center:'face',eta:1e-4,model:'vector',convention:'faces'},angular:{p:7,q:3,center:'vertex',eta:1e-4,model:'vector',convention:'faces'},central:{p:7,q:3,center:'vertex',eta:0,model:'vector',convention:'faces'},octagonal:{p:8,q:3,center:'face',eta:1e-4,model:'vector',convention:'faces'},triangular:{p:3,q:7,center:'vertex',eta:0,model:'vector',convention:'ball'},scalar:{p:7,q:3,center:'face',eta:0,model:'scalar',convention:'faces'},honeycomb:{p:6,q:3,layers:5,center:'vertex',eta:1e-4,model:'vector',convention:'faces'}};
  setConfig({...getConfig(),layers:2,betaBoundary:1,angles:'all',disorder:0,...presets[$('preset').value]});
};
for(const id of ['projection','lattice-style'])$(id).addEventListener('change',()=>{if(result){renderGeometry();renderMode();status('Drawing updated. The spectrum and physical coordinates are unchanged.');}});
for(const f of fields)$(f).addEventListener('input',()=>{document.body.dataset.stale=String(Boolean(result));});
$('model').addEventListener('change',()=>{const scalar=$('model').value==='scalar';$('eta').disabled=scalar;if(scalar)$('eta').value=0;});
$('mode-index').oninput=()=>{const n=Number($('mode-index').value);if(!result||!Number.isInteger(n)||n<0||n>=result.modes.length)return;selected=n;renderMode();};
$('mode-slider').oninput=()=>{if(result){selected=Number($('mode-slider').value);renderMode();}};
$('arrow-scale').oninput=()=>{if(result)renderMode();};
$('plot-grid').addEventListener('click',e=>{const node=e.target.closest('[data-mode]');if(node&&result){selected=Number(node.dataset.mode);renderMode();}});
$('plot-grid').addEventListener('keydown',e=>{const node=e.target.closest('[data-mode]');if(node&&['Enter',' '].includes(e.key)){e.preventDefault();selected=Number(node.dataset.mode);renderMode();}});
$('update-radial').onclick=()=>{if(result)try{renderRadial();status('Radial profile updated.');}catch(e){status(e.message,true);}};
$('animate').onclick=()=>{
  if(!result||result.dim!==2)return;
  if(animation){stopAnimation();$('plot-mode').innerHTML=figures.mode;return;}
  animationStart=performance.now();$('animate').textContent='Pause animation';
  let last=0;const frame=t=>{if(t-last>65){const phase=Math.sin((t-animationStart)/650);$('plot-mode').innerHTML=lattice(result,{...view(),mode:selected,arrowScale:Number($('arrow-scale').value),phase});last=t;}animation=requestAnimationFrame(frame);};animation=requestAnimationFrame(frame);
};
$('mode-vectors').onclick=()=>{if(result)download(eigenvectorCSV(),`${stem()}-eigenvectors.csv`);};
$('save-config').onclick=()=>{try{const c=validateConfig(getConfig());download(JSON.stringify({format:'hyperphonon-browser-input',version:1,config:c},null,2),'hyperphonon-input.json','application/json');}catch(e){status(e.message,true);}};
$('load-config').onchange=async e=>{try{const f=e.target.files[0];if(!f)return;if(f.size>100000)throw Error('Input JSON is too large.');const data=JSON.parse(await f.text()),c=validateConfig(data.config||data);stopWorker();setConfig(c);status('Inputs loaded. Calculate the lattice to update the results.');}catch(e){status(e.message,true);}finally{$('load-config').value='';}};
$('save-results').onclick=()=>{if(result)download(JSON.stringify({format:'hyperphonon-browser-session',version:1,result,sweep:sweepResult,view:view(),analysis:analysis?.session()},null,0),`${stem()}-session.json`,'application/json');};
function validateSession(data){
  if(data.format!=='hyperphonon-browser-session'||data.version!==1||!data.result)throw Error('Select a saved Hyperphonon browser session JSON.');
  const r=data.result;validateConfig(r.config);const g=r.patch,N=g?.z?.length,n=r.modes?.length,dim=r.config.model==='vector'?2:1;
  const finiteArray=(a,len)=>Array.isArray(a)&&a.length===len&&a.every(Number.isFinite);
  if(!N||N>MAX_SITES||!n||n>N*dim||r.dim!==dim||!g.z.every(z=>finiteArray(z,2)&&(g.flat||Math.hypot(...z)<1))||!finiteArray(g.layers,N)||!finiteArray(g.degrees,N)||!Array.isArray(g.boundary)||g.boundary.length!==N||!g.boundary.every(x=>typeof x==='boolean')||!Number.isFinite(g.a)||g.a<=0||g.p!==r.config.p||g.q!==r.config.q)throw Error('Saved lattice data are incomplete or invalid.');
  if(!Array.isArray(g.edges)||!g.edges.every(e=>finiteArray(e,2)&&e.every(i=>Number.isInteger(i)&&i>=0&&i<N)))throw Error('Invalid bonds in the saved session.');
  if(!finiteArray(r.values,n)||!Array.isArray(r.eigenvectors)||r.eigenvectors.length!==n||!r.eigenvectors.every(u=>finiteArray(u,N*dim))||!r.modes.every((m,i)=>m.index===i&&['omega','lambda','ipr','participation','boundaryWeight'].every(k=>Number.isFinite(m[k])))||!r.summary||!Object.values(r.summary).every(Number.isFinite)||r.summary.sites!==N||r.summary.dof!==n)throw Error('Saved eigenvalues, eigenvectors, or diagnostics are incomplete.');
  if(data.sweep){const s=data.sweep;validateConfig(s.config);if(!Array.isArray(s.rows)||s.rows.length<2||s.rows.length>20||JSON.stringify(s.config)!==JSON.stringify(r.config)||!s.rows.every(row=>Number.isFinite(row.eta)&&row.eta>0&&finiteArray(row.frequencies,n)))throw Error('Invalid angular sweep in session.');}
  if(data.view&&(!['poincare','klein'].includes(data.view.projection)||!['shells','blue-lines'].includes(data.view.style)))throw Error('Invalid drawing options in saved session.');
  return data;
}
$('load-results').onchange=async e=>{try{const f=e.target.files[0];if(!f)return;if(f.size>80000000)throw Error('Session JSON exceeds 80 MB.');const data=validateSession(JSON.parse(await f.text()));stopWorker();stopAnimation();result=data.result;sweepResult=data.sweep||null;setConfig(result.config);$('projection').value=data.view?.projection??'poincare';$('lattice-style').value=data.view?.style??'shells';renderAll();analysis?.restore(data.analysis);status('Saved calculation opened. Numerical diagnostics are those recorded in the file.');}catch(e){status(e.message,true);}finally{$('load-results').value='';}};
$('download-diagnostics').onclick=()=>{if(result)download(csv(diagnosticsRows()),`${stem()}-diagnostics.csv`);};
$('download-edges').onclick=()=>{if(result)download(csv(edgesRows()),`${stem()}-bonds.csv`);};
$('download-nodes').onclick=()=>{if(result)download(csv(nodesRows()),`${stem()}-sites.csv`);};
$('download-all').onclick=()=>{
  if(!result)return;try{
    const files=Object.fromEntries(Object.entries(datasets).map(([name,rows])=>[`${name}.csv`,csv(rows)]));
    files['sites.csv']=csv(nodesRows());files['bonds.csv']=csv(edgesRows());files['diagnostics.csv']=csv(diagnosticsRows());files['eigenvectors.csv']=eigenvectorCSV();files['inputs.json']=JSON.stringify(result.config,null,2);files['view.json']=JSON.stringify(view(),null,2);files['analysis-settings.json']=JSON.stringify(analysis?.session(),null,2);
    files['README.txt']=`Hyperphonon browser ${VERSION}\nAll numbers are unrounded calculation values.\nInputs in inputs.json. Units and normalization in the site README.\nMode CSV is the selected mode ${selected}. Radial CSV uses indices ${radialIndices[0]} through ${radialIndices[radialIndices.length-1]}.\nEigenvectors are orthonormal mass-weighted coordinates. Components at clamped sites are zero.\nSweep, control, flow, sensitivity, rigidity and disorder tables are included only after running those analyses.\n`;
    download(zip(files),`${stem()}-all-data.zip`);status('Exported every available result table and eigenvector in one ZIP.');
  }catch(e){status(e.message,true);}
};
analysis=createAnalysisUI({getResult:()=>result,figure:updateFigure,dataset:(name,rows)=>{datasets[name]=rows;},clear:name=>{delete figures[name];delete datasets[name];const area=$(`plot-${name}`);if(area)area.innerHTML='<div class="empty-plot">Run the analysis to update this figure.</div>';for(const b of document.querySelectorAll(`[data-plot="${name}"] button`))b.disabled=true;}});
// Start with a real 135-site face-centered triangular patch.
if(typeof Worker==='undefined'){status('This browser does not support Web Workers. Use a current browser.',true);}else runTask();
