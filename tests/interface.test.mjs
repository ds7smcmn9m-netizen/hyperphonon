// DOM contract tests exercise application events without a graphical browser.
// Numerical work is real; only browser surfaces and worker messaging are mocked.
import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {calculate,sweep} from '../js/physics.js';
import {momentAnalysis,MOMENT_DEFAULTS} from '../js/moments.js';
import {chengBands} from '../js/cheng.js';
import {betaSweep,rigidityCounts,sensitivity,disorderEnsemble} from '../js/control.js';
class Element {
  constructor(id=''){this.id=id;this.value='';this.disabled=false;this.hidden=false;this.dataset={};this.children=[];this.events={};this.textContent='';this.innerHTML='';}
  addEventListener(name,fn){(this.events[name]??=[]).push(fn);}
  append(x){this.children.push(x);}
  remove(){}
  click(){this.onclick?.({target:this});for(const f of this.events.click||[])f({target:this});}
  reportValidity(){return true;}
  closest(){return null;}
}
const html=fs.readFileSync(new URL('../index.html',import.meta.url),'utf8'),elements=new Map();
for(const m of html.matchAll(/\bid="([^"]+)"/g))elements.set(m[1],new Element(m[1]));
for(const m of html.matchAll(/<[^>]+id="([^"]+)"[^>]*\bhidden\b[^>]*>/g))elements.get(m[1]).hidden=true;
for(const m of html.matchAll(/<input\b([^>]+)>/g)){const id=/\bid="([^"]+)"/.exec(m[1])?.[1],value=/\bvalue="([^"]*)"/.exec(m[1])?.[1];if(id&&value!==undefined)elements.get(id).value=value;}
for(const m of html.matchAll(/<select\b[^>]*id="([^"]+)"[^>]*>([\s\S]*?)<\/select>/g)){const options=[...m[2].matchAll(/<option\b([^>]*)>([^<]*)/g)],selected=options.find(x=>/\bselected\b/.test(x[1]))||options[0];elements.get(m[1]).value=/value="([^"]*)"/.exec(selected[1])?.[1]??selected[2];}
const areas=[...html.matchAll(/class="plot-actions" data-plot="([^"]+)"/g)].map(m=>{const e=new Element();e.dataset.plot=m[1];return e;});
const doc={body:new Element('body'),getElementById:id=>elements.get(id),createElement:()=>new Element(),querySelectorAll:selector=>{
  if(selector==='.plot-actions')return areas;
  const name=/data-plot="([^"]+)"/.exec(selector)?.[1];return areas.filter(a=>a.dataset.plot===name).flatMap(a=>a.children);
}};
const messages=[];
class WorkerStub {
  constructor(){this.stopped=false;}
  postMessage(data){queueMicrotask(()=>{if(this.stopped)return;try{const o=data.options||{};const result=data.type==='betaSweep'?betaSweep(data.config,data.betas,o):data.type==='rigidity'?rigidityCounts(data.config,o):data.type==='sensitivity'?sensitivity(data.config,o):data.type==='disorder'?disorderEnsemble(data.config,o):data.type==='moments'?momentAnalysis(data.settings,data.current):data.type==='cheng'?chengBands(data.settings):data.type==='sweep'?sweep(data.config,data.min,data.max,data.steps):calculate(data.config);messages.push(data);this.onmessage({data:{type:'result',task:data.type,result}});}catch(e){this.onmessage({data:{type:'error',message:e.message}});}});}
  terminate(){this.stopped=true;}
}
globalThis.document=doc;globalThis.Worker=WorkerStub;
await import('../js/app.js');
const tick=()=>new Promise(resolve=>setImmediate(resolve));
test('Default app computes and renders every initial view',async()=>{
  await tick();assert.match(elements.get('status').textContent,/Complete: 135 sites, 270 modes/);assert.match(elements.get('stats').innerHTML,/Numerical zero modes/);
  for(const name of ['lattice','spectrum','dos','ipr','mode','radial','idos'])assert.ok(elements.get(`plot-${name}`).innerHTML.startsWith('<svg'),name);
  assert.equal(elements.get('mode-index').value,3);assert.equal(elements.get('run').disabled,false);assert.equal(elements.get('save-results').disabled,false);
});
test('Mode selection updates the displayed vector and CSV source',()=>{
  elements.get('mode-index').value='7';elements.get('mode-index').oninput();assert.match(elements.get('plot-mode').innerHTML,/Mode 7/);assert.equal(elements.get('mode-slider').value,7);
});
test('Radial input errors are reported, then recover',()=>{
  elements.get('radial-start').value='20';elements.get('radial-end').value='3';elements.get('update-radial').onclick();assert.match(elements.get('status').textContent,/valid, inclusive/);
  elements.get('radial-start').value='3';elements.get('radial-end').value='4';elements.get('update-radial').onclick();assert.match(elements.get('status').textContent,/updated/);
});
test('Sweep uses the calculated config even if pending fields change',async()=>{
  elements.get('p').value='8';elements.get('run-sweep').onclick();await tick();assert.equal(messages.at(-1).config.p,3);assert.equal(messages.at(-1).config.center,'face');assert.match(elements.get('plot-sweep').innerHTML,/Angular-stiffness dependence/);assert.equal(areas.find(a=>a.dataset.plot==='sweep').children[0].disabled,false);
});
test('Scalar preset computes and disables the angular sweep',async()=>{
  elements.get('preset').value='scalar';elements.get('preset').onchange();assert.equal(elements.get('eta').value,0);
  for(const f of elements.get('config-form').events.submit)f({preventDefault(){}});await tick();assert.match(elements.get('result-title').textContent,/Scalar/);assert.equal(elements.get('run-sweep').disabled,true);assert.equal(elements.get('animate').disabled,true);assert.ok(elements.get('plot-sweep').innerHTML.includes('Compare sorted'));
});
test('All figures offer PNG, SVG, and CSV controls',()=>{
  assert.equal(areas.length,22);for(const a of areas)assert.deepEqual(a.children.map(b=>b.textContent),['PNG','SVG','CSV']);
});
test('Projection switches the drawing without starting another numerical calculation',()=>{
  const count=messages.length;elements.get('projection').value='klein';for(const f of elements.get('projection').events.change)f();
  assert.match(elements.get('plot-lattice').innerHTML,/Klein lattice/);assert.match(elements.get('geometry-note').textContent,/straight/);assert.equal(messages.length,count);
});
test('Loading legacy inputs restores vertex centering',async()=>{
  const legacy={p:7,q:3,layers:2,convention:'faces',model:'vector',boundary:'free',k:1,mass:1,eta:1e-4,bins:40,radialBins:12,tolerance:1e-9};
  await elements.get('load-config').onchange({target:{files:[{size:500,text:async()=>JSON.stringify(legacy)}]}});
  assert.equal(elements.get('center').value,'vertex');for(const f of elements.get('config-form').events.submit)f({preventDefault(){}});await tick();assert.match(elements.get('status').textContent,/61 sites/);
});
test('Moment button opens the panel and settings expose the requested defaults',()=>{
  assert.equal(elements.get('moment-panel').hidden,true);elements.get('open-moments').onclick();assert.equal(elements.get('moment-panel').hidden,false);assert.match(elements.get('plot-paper-fraction').innerHTML,/subgap fractions/);
  elements.get('moment-configure').onclick();assert.equal(elements.get('moment-settings').open,true);assert.equal(elements.get('moment-A').value,'2.65e-7');assert.equal(elements.get('moment-beta').value,'0.55');assert.equal(elements.get('moment-alpha').value,'-2');
});
test('Moment defaults generate real plots, the Sela (2026) profile label, and downloadable tables',async()=>{
  elements.get('run-moments').onclick();await tick();assert.match(elements.get('moment-summary').innerHTML,/0.794911/);assert.match(elements.get('moment-summary').innerHTML,/error profile of Sela, Cheng and Sun/);
  for(const name of ['moment-fit','moment-residual','moment-raw','moment-weights','moment-kernel','moment-stability'])assert.ok(elements.get('plot-'+name).innerHTML.startsWith('<svg'),name);
  assert.equal(areas.find(a=>a.dataset.plot==='moment-fit').children[0].disabled,false);
});
test('Moment options change the fitted interval and reject missing custom weights',async()=>{
  elements.get('moment-covariance').value='residual';elements.get('moment-distribution').value='student';elements.get('run-moments').onclick();await tick();assert.match(elements.get('moment-summary').innerHTML,/Student-t/);
  elements.get('moment-weighting').value='custom';elements.get('run-moments').onclick();await tick();assert.match(elements.get('moment-status').textContent,/Custom weights|Missing custom/);elements.get('reset-moment-profile').onclick();
});
test('Cheng representation controls produce two- and four-band plots',async()=>{
  elements.get('run-cheng').onclick();await tick();for(const name of ['cheng-one','cheng-two'])assert.ok(elements.get('plot-'+name).innerHTML.startsWith('<svg'));assert.match(elements.get('cheng-status').textContent,/Calculated 201 points/);
});
test('Moment settings files load and a full session restores both analysis workflows',async()=>{
  await elements.get('load-moment-settings').onchange({target:{files:[{size:1000,text:async()=>JSON.stringify({settings:{...MOMENT_DEFAULTS,beta:.6}})}]}});assert.equal(elements.get('moment-beta').value,.6);
  const config={p:7,q:3,layers:2,convention:'faces',center:'vertex',model:'vector',boundary:'free',k:1,mass:1,eta:.0001,bins:40,radialBins:12,tolerance:1e-9};
  const data={format:'hyperphonon-browser-session',version:1,result:calculate(config),analysis:{moment:MOMENT_DEFAULTS,bands:{samples:11,k:1,mass:1,min:0,max:2*Math.PI}}};
  await elements.get('load-results').onchange({target:{files:[{size:10000,text:async()=>JSON.stringify(data)}]}});await tick();assert.match(elements.get('moment-summary').innerHTML,/0.794911/);assert.match(elements.get('cheng-status').textContent,/Calculated 11 points/);
});
test('Changing the finite patch clears the previous current-patch moment analysis',async()=>{
  elements.get('moment-source').value='current';elements.get('run-moments').onclick();await tick();assert.match(elements.get('moment-summary').innerHTML,/Current finite patch/);
  for(const f of elements.get('config-form').events.submit)f({preventDefault(){}});await tick();assert.match(elements.get('moment-summary').textContent,/finite patch changed/);assert.match(elements.get('plot-moment-fit').innerHTML,/Run the analysis/);
});

test('Angular-control panel: energy scatter, boundary sweep, rigidity, sensitivity and disorder on a heptagonal patch',async()=>{
  for(const[k,v]of Object.entries({p:7,q:3,layers:2,center:'vertex',convention:'faces',model:'vector',eta:1e-4,betaBoundary:1,angles:'all',disorder:0,boundary:'free'}))elements.get(k).value=v;
  elements.get('config-form').events.submit[0]({preventDefault(){}});await tick();
  assert.match(elements.get('status').textContent,/Complete: 61 sites, 122 modes/);assert.ok(elements.get('plot-energy').innerHTML.startsWith('<svg'));assert.equal(elements.get('run-control').disabled,false);
  elements.get('control-betas').value='0.5, 1, 2';elements.get('run-control').onclick();await tick();
  assert.ok(elements.get('plot-control').innerHTML.startsWith('<svg'));assert.ok(elements.get('plot-flow').innerHTML.startsWith('<svg'));assert.match(elements.get('control-report').innerHTML,/Boundary sweep/);
  elements.get('run-rigidity').onclick();await tick();assert.match(elements.get('control-report').innerHTML,/<td>interior<\/td><td>\d+<\/td><td>\d+<\/td>/);
  elements.get('run-sensitivity').onclick();await tick();assert.ok(elements.get('plot-sensitivity').innerHTML.startsWith('<svg'));assert.match(elements.get('control-report').innerHTML,/complete multiplets/);
  elements.get('control-count').value='3';elements.get('run-disorder').onclick();await tick();assert.match(elements.get('control-report').innerHTML,/3 patterns/);
});
test('Honeycomb preset builds a Euclidean patch and draws straight bonds',async()=>{
  elements.get('preset').value='honeycomb';elements.get('preset').onchange();assert.equal(elements.get('p').value,6);assert.equal(elements.get('layers').value,5);
  elements.get('config-form').events.submit[0]({preventDefault(){}});await tick();
  assert.match(elements.get('status').textContent,/Complete: 181 sites, 362 modes/);assert.match(elements.get('plot-lattice').innerHTML,/Euclidean lattice \{6,3\}/);assert.ok(!/A\d/.test(elements.get('plot-lattice').innerHTML.match(/data-bond="[^"]+" d="([^"]+)"/)[1]));
  assert.match(elements.get('geometry-note').textContent,/Euclidean tiling/);
});
