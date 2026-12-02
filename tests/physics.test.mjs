import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {calculate,makePatch,matrix,eigh,histogram,radialProfile,sweep,validateConfig} from '../js/physics.js';
import {csv,zip,crc32,addPngDpi} from '../js/export.js';
import {chart,lattice} from '../js/plots.js';
const reference=JSON.parse(fs.readFileSync(new URL('./python-reference.json',import.meta.url)));
const c=reference.cases.find(x=>x.name==='heptagon-angular').config;
const near=(a,b,t=2e-11)=>assert.ok(Math.abs(a-b)<t,`${a} != ${b} (tolerance ${t})`);
for(const r of reference.cases)test(`Python NumPy comparison: ${r.name}`,()=>{
  const out=calculate(r.config);assert.equal(out.summary.sites,r.sites);assert.equal(out.summary.edges,r.edges);assert.equal(out.summary.angles,r.angles);assert.equal(out.values.length,r.values.length);
  out.values.forEach((v,i)=>near(v,r.values[i]));assert.ok(out.summary.eigenResidual<1e-11);
  if(r.matrix){
    const g=makePatch(c.p,c.q,c.layers,c.convention),{D}=matrix(g,c);
    D.forEach((v,i)=>near(v,r.matrix[Math.floor(i/D.length**.5)][i%(D.length**.5)]));
    g.z.forEach((z,i)=>z.forEach((v,j)=>near(v,r.z[i][j],1e-12)));
  }
});
test('Free angular patch: rigid isometries, orthonormal modes, normalized weights',()=>{
  const r=calculate(c);assert.equal(r.summary.zeroModes,3);
  for(let k=0;k<r.modes.length;k++){
    const u=r.eigenvectors[k];near(u.reduce((a,b)=>a+b*b,0),1,1e-12);
    assert.ok(r.modes[k].participation<=1+1e-12);assert.ok(r.modes[k].boundaryWeight>=0&&r.modes[k].boundaryWeight<=1+1e-12);
    if(k>0)near(u.reduce((s,v,i)=>s+v*r.eigenvectors[k-1][i],0),0,1e-12);
  }
  const {D,active}=matrix(r.patch,c),n=active.length;
  const killing=r.patch.z.map(([x,y])=>{const scale=2/(1-x*x-y*y);return [scale*(1-x*x+y*y),scale*(-2*x*y)];}).flat();
  let res=0;for(let i=0;i<n;i++){let v=0;for(let j=0;j<n;j++)v+=D[i*n+j]*killing[j];res+=v*v;}assert.ok(Math.sqrt(res)<1e-11);
});
test('Central-force rank matches 2N − E for free {7,3}',()=>{
  const r=calculate({...c,eta:0});assert.equal(r.summary.zeroModes,2*r.summary.sites-r.summary.edges);
});
test('Clamping removes coordinates and keeps boundary components zero',()=>{
  const r=calculate({...c,boundary:'clamped'});assert.equal(r.summary.zeroModes,0);
  for(const u of r.eigenvectors)for(let i=0;i<r.patch.z.length;i++)if(r.patch.boundary[i]){assert.equal(u[2*i],0);assert.equal(u[2*i+1],0);}
});
test('Frequency scales with sqrt(k/m)',()=>{
  const a=calculate(c),b=calculate({...c,k:9,mass:4});a.values.forEach((v,i)=>near(b.values[i],v*9/4));
});
test('DOS area and averaged radial total weight are one',()=>{
  const r=calculate(c),h=histogram(r),p=radialProfile(r,[3,4]);near(h.reduce((s,b)=>s+b.density*(b.upper-b.lower),0),1);assert.equal(h.reduce((s,b)=>s+b.count,0),r.modes.length);near(p.reduce((s,b)=>s+b.totalWeight,0),1);assert.equal(p.reduce((s,b)=>s+b.sites,0),r.summary.sites);
});
test('Angular sweep is sorted-rank monotonic and retains every rank',()=>{
  const s=sweep({...c,layers:1},1e-6,.01,4);assert.equal(s.rows.length,4);
  for(let i=1;i<s.rows.length;i++)s.rows[i].frequencies.forEach((w,k)=>assert.ok(w*w+1e-12>=s.rows[i-1].frequencies[k]**2));
});
test('Invalid configurations and oversized patches fail explicitly',()=>{
  assert.throws(()=>validateConfig({...c,p:3,q:3}),/hyperbolic/);assert.doesNotThrow(()=>validateConfig({...c,p:6,q:3}));assert.throws(()=>validateConfig({...c,angles:'some'}),/Retained/);assert.throws(()=>validateConfig({...c,disorder:1}),/Disorder/);assert.throws(()=>validateConfig({...c,mass:0}),/positive/);assert.throws(()=>validateConfig({...c,model:'scalar'}),/Angular/);assert.throws(()=>makePatch(7,3,6),/exceeds the limit of 1400 sites/);assert.equal(makePatch(7,3,6,'faces',4000,'vertex',false).z.length,3481);assert.throws(()=>sweep(c,0,1,5),/minimum/);
});
test('Symmetric solver handles one coordinate, repeated roots, and a known 2×2 case',()=>{
  near(eigh([3],1).values[0],3);assert.deepEqual(eigh([2,0,0,2],2).values,[2,2]);const x=eigh([2,1,1,2],2);near(x.values[0],1);near(x.values[1],3);
});
test('CSV preserves floating point values and escapes text',()=>{
  assert.equal(csv([['a','quote"','comma,'],[1e-14,2,3]]),'a,"quote""","comma,"\r\n1e-14,2,3\r\n');
});
test('ZIP contains file names, payloads, and a valid CRC32',async()=>{
  const blob=zip({'spectrum.csv':'mode,omega\r\n0,0\r\n','inputs.json':'{}'}),b=new Uint8Array(await blob.arrayBuffer()),v=new DataView(b.buffer);
  assert.equal(v.getUint32(0,true),0x04034b50);assert.equal(v.getUint32(b.length-22,true),0x06054b50);assert.equal(v.getUint16(b.length-12,true),2);
  assert.equal(v.getUint32(14,true),crc32(new TextEncoder().encode('mode,omega\r\n0,0\r\n')));
});
test('PNG DPI metadata uses physical pixels per meter and valid CRC',async()=>{
  const bytes=new Uint8Array([137,80,78,71,13,10,26,10,0,0,0,13,73,72,68,82,...new Array(17).fill(0),0,0,0,0,73,69,78,68,0,0,0,0]);
  const out=new Uint8Array(await addPngDpi(bytes,300).arrayBuffer()),dv=new DataView(out.buffer);assert.equal(new TextDecoder().decode(out.subarray(37,41)),'pHYs');assert.equal(dv.getUint32(41),11811);assert.equal(dv.getUint32(45),11811);assert.equal(out[49],1);assert.equal(dv.getUint32(50),crc32(out.subarray(37,50)));
});
test('Every plot is self-contained SVG with finite coordinates',()=>{
  const r=calculate(c);for(const s of [lattice(r),lattice(r,{mode:3}),chart({title:'Spectrum',xLabel:'index',yLabel:'omega',series:[{points:r.modes.map(m=>({x:m.index,y:m.omega}))}]})]){assert.ok(s.startsWith('<svg'));assert.ok(s.includes('xmlns='));assert.ok(!s.includes('NaN'));assert.ok(!s.includes('Infinity'));}
});
