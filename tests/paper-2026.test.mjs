import test from 'node:test';
import assert from 'node:assert/strict';
import {makePatch,matrix,calculate} from '../js/physics.js';
const base={p:3,q:7,layers:3,convention:'ball',model:'vector',boundary:'free',eta:0,k:1,mass:1,bins:40,radialBins:12,tolerance:1e-9};
test('2026 comparison keeps the published frequency cutoff separate from the public-script energy cutoff',()=>{
  for(const[center,N,small,large]of[['vertex',85,11,27],['face',135,15,42]]){
    const r=calculate({...base,center});assert.equal(r.summary.sites,N);assert.equal(r.summary.zeroModes,3);
    assert.equal(r.values.filter(E=>E<.0836).length,small);
    assert.equal(r.values.filter(E=>E<.795**2).length,large);
    assert.notEqual(.0836,.795**2);
  }
});
test('Safe-order local bulk moments are independent of vertex or face centering',()=>{
  const moments=[];
  for(const center of['vertex','face']){
    const g=makePatch(3,7,4,'ball',420,center),{D,active}=matrix(g,base),n=active.length,cols=center==='vertex'?[0,1]:[0,1,2,3,4,5];
    const mu=new Array(9).fill(0);
    for(const col of cols){let v=new Float64Array(n);v[col]=1;mu[0]+=1/cols.length;
      for(let order=1;order<=8;order++){const w=new Float64Array(n);for(let i=0;i<n;i++)for(let j=0;j<n;j++)w[i]+=D[i*n+j]*v[j];mu[order]+=w[col]/cols.length;v=w;}
    }moments.push(mu);
  }
  moments[0].forEach((v,i)=>assert.ok(Math.abs(v-moments[1][i])/Math.max(1,Math.abs(v))<2e-12,`Moment ${i} differs.`));
});
