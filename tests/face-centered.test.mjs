import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {calculate,makePatch,matrix,distance,ray,translate,sweep,validateConfig} from '../js/physics.js';
import {diskPoint,diskVector,lattice} from '../js/plots.js';
const reference=JSON.parse(fs.readFileSync(new URL('./face-reference.json',import.meta.url)));
const near=(a,b,t=5e-11)=>assert.ok(Math.abs(a-b)<t,`${a} != ${b}, tolerance ${t}`);
for(const ref of reference.cases)test(`Independent Python face-patch comparison: ${ref.name}`,()=>{
  const r=calculate(ref.config);assert.equal(r.summary.sites,ref.sites);assert.equal(r.summary.edges,ref.edges);assert.equal(r.summary.angles,ref.angles);assert.equal(r.values.length,ref.values.length);
  r.values.forEach((v,i)=>near(v,ref.values[i]));
  for(const z of r.patch.z)assert.ok(ref.z.some(w=>Math.hypot(z[0]-w[0],z[1]-w[1])<1e-10),'Coordinate absent from independent reference.');
  assert.ok(r.summary.eigenResidual<1e-11);assert.equal(r.summary.crossingCount,0);
});

test('Every face seed is a regular central polygon without an origin vertex or central diagonals',()=>{
  for(const[p,q]of[[3,7],[4,5],[5,4],[7,3],[8,3],[12,3]]){
    const g=makePatch(p,q,1,'faces',420,'face'),rho=Math.tanh(Math.acosh(1/(Math.tan(Math.PI/p)*Math.tan(Math.PI/q)))/2);
    assert.equal(g.layers.filter(x=>x===0).length,p);assert.ok(rho>0);
    for(const z of g.z)assert.ok(Math.hypot(...z)>=rho-1e-12);
    for(let i=0;i<p;i++)near(Math.hypot(...g.z[i]),rho);
    const central=g.edges.filter(([i,j])=>i<p&&j<p);assert.equal(central.length,p);
    for(let i=0;i<p;i++)assert.ok(central.some(([a,b])=>(a===i&&b===(i+1)%p)||(b===i&&a===(i+1)%p)));
  }
});
test('Face-centered patches have unique sites, unique bonds, equal geodesic lengths, and correct interior degrees',()=>{
  for(const[p,q]of[[3,7],[4,5],[7,3],[8,3]])for(const convention of['ball','faces']){
    const g=makePatch(p,q,2,convention,420,'face');assert.equal(new Set(g.edges.map(e=>e.join(','))).size,g.edges.length);
    for(let i=0;i<g.z.length;i++)for(let j=i+1;j<g.z.length;j++)assert.ok(Math.hypot(g.z[i][0]-g.z[j][0],g.z[i][1]-g.z[j][1])>1e-8);
    for(const[i,j]of g.edges){assert.ok(i<j);near(distance(g.z[i],g.z[j]),g.a);}
    g.degrees.forEach((d,i)=>{assert.ok(d<=q);if(!g.boundary[i])assert.equal(d,q);});assert.equal(g.crossingCount,0);
    const reached=new Set([0]);for(let step=0;step<g.z.length;step++)for(const[i,j]of g.edges){if(reached.has(i))reached.add(j);if(reached.has(j))reached.add(i);}assert.equal(reached.size,g.z.length);
  }
});
test('Planar face traversal finds exactly p-sided bounded faces and satisfies Euler',()=>{
  for(const[p,q]of[[3,7],[4,5],[7,3],[8,3]]){
    const g=makePatch(p,q,2,'faces',420,'face'),nn=g.z.map(()=>[]),visited=new Set(),faces=[];
    for(const[i,j]of g.edges){nn[i].push(j);nn[j].push(i);}
    nn.forEach((n,i)=>n.sort((j,k)=>{const a=ray(g.z[i],g.z[j]),b=ray(g.z[i],g.z[k]);return Math.atan2(a[1],a[0])-Math.atan2(b[1],b[0]);}));
    for(const[i,j]of g.edges)for(const start of[[i,j],[j,i]]){
      if(visited.has(start.join(',')))continue;let[a,b]=start;const face=[];
      do{visited.add(`${a},${b}`);face.push(a);const next=nn[b][(nn[b].indexOf(a)+nn[b].length-1)%nn[b].length];a=b;b=next;assert.ok(face.length<=2*g.edges.length);}while(a!==start[0]||b!==start[1]);faces.push(face);
    }
    const exterior=faces.reduce((largest,f)=>f.length>largest.length?f:largest,[]),bounded=faces.filter(f=>f!==exterior);
    assert.ok(bounded.every(f=>f.length===p));assert.equal(g.z.length-g.edges.length+bounded.length,1);
  }
});
test('Default 135-site triangular face patch has three rigid modes and no crossings',()=>{
  const r=calculate({...reference.cases[0].config,layers:3});assert.equal(r.summary.sites,135);assert.equal(r.summary.edges,315);assert.equal(r.summary.zeroModes,3);assert.equal(r.summary.unstableModes,0);assert.equal(r.summary.crossingCount,0);
});
test('Projection conversion and its vector Jacobian agree with finite differences',()=>{
  for(const z of[[.2,-.3],[-.7,.1],[0,0]]){
    const u=[.3,.4],v=diskVector(z,u,'klein'),eps=1e-6,s=Math.tanh(eps*Math.hypot(...u)/2),m=Math.hypot(...u),plus=diskPoint(translate(z,u.map(x=>s*x/m)),'klein'),minus=diskPoint(translate(z,u.map(x=>-s*x/m)),'klein');
    near(v[0],(plus[0]-minus[0])/(2*eps),2e-10);near(v[1],(plus[1]-minus[1])/(2*eps),2e-10);
    const k=diskPoint(z,'klein'),back=k.map(x=>x/(1+Math.sqrt(1-k[0]**2-k[1]**2)));near(back[0],z[0]);near(back[1],z[1]);
  }
});
test('Klein drawing has one straight segment per real bond and leaves all physics unchanged',()=>{
  const r=calculate(reference.cases[0].config),before=JSON.stringify(r),svg=lattice(r,{projection:'klein',style:'blue-lines'});
  const paths=[...svg.matchAll(/data-bond="\d+-\d+" d="([^"]+)"/g)];assert.equal(paths.length,r.patch.edges.length);assert.ok(paths.every(p=>p[1].includes('L')&&!p[1].includes('A')));assert.equal(JSON.stringify(r),before);
  assert.ok(!svg.includes('NaN'));assert.ok(!svg.includes('Infinity'));
});
test('Poincaré SVG arcs follow the shorter geodesic inside the disk',()=>{
  const r=calculate({...reference.cases[0].config,layers:3}),svg=lattice(r,{style:'blue-lines'});
  for(const m of svg.matchAll(/data-bond="(\d+)-(\d+)" d="M([^"]+)"/g)){
    const i=Number(m[1]),j=Number(m[2]),a=m[3].split('A');if(a.length<2)continue;
    const[x1,y1]=a[0].split(',').map(Number),parts=a[1].split(' '),rad=+parts[0].split(',')[0],sweep=+parts[3],[x2,y2]=parts[4].split(',').map(Number);
    const d=Math.hypot(x1-x2,y1-y2),h=Math.sqrt(Math.max(0,rad*rad-d*d/4)),sign=sweep===1?1:-1,cx=(x1+x2)/2+sign*h*(y1-y2)/d,cy=(y1+y2)/2-sign*h*(x1-x2)/d;
    const a1=Math.atan2(y1-cy,x1-cx),a2=Math.atan2(y2-cy,x2-cx);let delta=a2-a1;if(sweep===1&&delta<0)delta+=2*Math.PI;if(sweep===0&&delta>0)delta-=2*Math.PI;
    for(const fraction of[.25,.5,.75]){const z=[(cx+rad*Math.cos(a1+delta*fraction)-400)/208,-(cy+rad*Math.sin(a1+delta*fraction)-280)/208];assert.ok(Math.hypot(...z)<1);near(distance(r.patch.z[i],z)+distance(z,r.patch.z[j]),r.patch.a,2e-9);}
  }
});
test('Face-centered angular sweep preserves sorted-rank monotonicity',()=>{
  const s=sweep({...reference.cases[0].config,layers:1},1e-6,.01,4);for(let i=1;i<s.rows.length;i++)s.rows[i].frequencies.forEach((v,k)=>assert.ok(v*v+1e-12>=s.rows[i-1].frequencies[k]**2));
});
test('Legacy inputs retain vertex-centered geometry; unknown centers fail',()=>{
  const old={...reference.cases[0].config,p:7,q:3};delete old.center;assert.equal(calculate(old).summary.sites,61);assert.throws(()=>validateConfig({...old,center:'missing'}),/centered/);
});
