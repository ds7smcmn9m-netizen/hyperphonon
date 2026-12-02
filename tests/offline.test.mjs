import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
const html=fs.readFileSync(new URL('../offline.html',import.meta.url),'utf8');
const map=JSON.parse(html.match(/type="importmap">([\s\S]*?)<\/script>/)[1]).imports;
const source=name=>Buffer.from(map['hyperphonon-'+name].split(',')[1],'base64').toString();
test('Offline bundle includes the new panels and a fully resolved module graph',()=>{
 assert.ok(html.includes('id="moment-panel"'));assert.ok(html.includes('id="moment-A"'));
 for(const key of Object.keys(map)){const code=Buffer.from(map[key].split(',')[1],'base64').toString();assert.ok(!code.includes("from './"),key);for(const match of code.matchAll(/from '(hyperphonon-[\w-]+)'/g))assert.ok(map[match[1]],match[1]);}
 assert.ok(source('analysis-ui').includes('offlineWorkerURL'));assert.ok(!source('analysis-ui').includes("new URL('./worker.js'"));
});
test('Bundled module worker calculates moments and bands without network imports',async()=>{
 const code=source('app'),json=code.match(/new Blob\(\[("(?:\\.|[^"\\])*")\]/)[1],worker=JSON.parse(json);assert.ok(!worker.includes("from './"));
 const oldSelf=globalThis.self,oldPost=globalThis.postMessage;let output=[];globalThis.self={};globalThis.postMessage=x=>output.push(x);
 try{await import('data:text/javascript;base64,'+Buffer.from(worker).toString('base64'));
  self.onmessage({data:{type:'moments',settings:{}}});let r=output.find(x=>x.type==='result');assert.ok(r);assert.ok(Math.abs(r.result.summary.omega-.7949111583226554)<1e-9);
  output=[];self.onmessage({data:{type:'cheng',settings:{samples:11}}});r=output.find(x=>x.type==='result');assert.equal(r.result.rows.length,22);
 }finally{globalThis.self=oldSelf;globalThis.postMessage=oldPost;}
});
