import {translate,patchGeometry} from './physics.js';
export const COLORS={ink:'#18282b',muted:'#657274',teal:'#17666b',orange:'#d26b36',grid:'#e3e8e4'};
export function diskPoint(z,projection='poincare'){
  if(projection!=='klein')return [...z];const s=2/(1+z[0]**2+z[1]**2);return [s*z[0],s*z[1]];
}
export function diskVector(z,u,projection='poincare'){
  // First convert the orthonormal intrinsic vector to a Poincaré derivative.
  const t=(1-z[0]**2-z[1]**2)/2,v=[t*u[0],t*u[1]];
  if(projection!=='klein')return v;
  const d=1+z[0]**2+z[1]**2,dot=z[0]*v[0]+z[1]*v[1];
  return [2*v[0]/d-4*z[0]*dot/d**2,2*v[1]/d-4*z[1]*dot/d**2];
}
export const esc=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&apos;'}[c]));
const fmt=x=>x===0?'0':Math.abs(x)<.001||Math.abs(x)>=10000?x.toExponential(1):Number(x.toPrecision(3)).toString();
export function blend(t){t=Math.max(0,Math.min(1,t));const a=[23,102,107],b=[210,107,54];return `rgb(${a.map((x,i)=>Math.round(x+(b[i]-x)*t)).join(',')})`;}
export function svgWrap(content,title,subtitle='',width=800,height=520){return `<svg xmlns="http://www.w3.org/2000/svg" width="${width}" height="${height}" viewBox="0 0 ${width} ${height}" role="img" aria-label="${esc(title)}"><title>${esc(title)}</title><rect width="100%" height="100%" fill="white"/><style>text{font-family:Arial,Helvetica,sans-serif;fill:${COLORS.ink}}.tick{font-size:16px;fill:${COLORS.muted}}.axis-label{font-size:18px}.figure-title{font-size:21px;font-weight:600}.subtitle{font-size:14px;fill:${COLORS.muted}}circle[data-mode]{cursor:pointer}circle[data-mode]:hover{stroke:#18282b;stroke-width:2}</style><text class="figure-title" x="70" y="32">${esc(title)}</text><text class="subtitle" x="70" y="54">${esc(subtitle)}</text>${content}</svg>`;}
function ticks(min,max,log){
  if(log){const out=[];for(let e=Math.ceil(Math.log10(min));e<=Math.floor(Math.log10(max));e++)out.push(10**e);return out.length?out:[min,max];}
  const raw=(max-min)/5,p=10**Math.floor(Math.log10(raw)),v=raw/p,step=(v<=1?1:v<=2?2:v<=5?5:10)*p;
  const out=[];for(let i=Math.ceil(min/step);i<=Math.floor(max/step);i++)out.push(i*step);return out;
}
export function chart({title,subtitle='',series=[],bars=[],xLabel,yLabel,xLog=false,yLog=false,xRange,yRange,legend='',step=false}){
  const W=800,H=520,L=85,R=36,T=88,B=78,pw=W-L-R,ph=H-T-B;
  const points=series.flatMap(s=>s.points).filter(p=>Number.isFinite(p.x)&&Number.isFinite(p.y)&&(!xLog||p.x>0)&&(!yLog||p.y>0));
  const xs=points.map(p=>p.x).concat(bars.flatMap(b=>[b.lower,b.upper])),ys=points.map(p=>p.y).concat(bars.map(b=>b.y));
  let [xmin,xmax]=xRange??[xLog?Math.min(...xs):Math.min(0,...xs),Math.max(...xs)];
  let [ymin,ymax]=yRange??[yLog?Math.min(...ys.filter(x=>x>0)):Math.min(0,...ys),Math.max(...ys)];
  if(!Number.isFinite(xmin)||!Number.isFinite(xmax)){xmin=xLog?1e-6:0;xmax=1;}
  if(!Number.isFinite(ymin)||!Number.isFinite(ymax)){ymin=yLog?1e-6:0;ymax=1;}
  if(xmax<=xmin)xmax=xmin+(xmin||1);if(ymax<=ymin)ymax=ymin+(ymin||1);
  if(!yRange)ymax=yLog?ymax*1.2:ymax+(ymax-ymin)*.08;
  const xf=x=>L+((xLog?Math.log10(x)-Math.log10(xmin):x-xmin)/(xLog?Math.log10(xmax/xmin):xmax-xmin))*pw;
  const yf=y=>T+ph-((yLog?Math.log10(y)-Math.log10(ymin):y-ymin)/(yLog?Math.log10(ymax/ymin):ymax-ymin))*ph;
  let out='';
  for(const y of ticks(ymin,ymax,yLog)){const py=yf(y);out+=`<path d="M${L} ${py}H${W-R}" stroke="${COLORS.grid}"/><text class="tick" x="${L-12}" y="${py+5}" text-anchor="end">${fmt(y)}</text>`;}
  for(const x of ticks(xmin,xmax,xLog)){const px=xf(x);out+=`<path d="M${px} ${T}V${H-B}" stroke="${COLORS.grid}"/><text class="tick" x="${px}" y="${H-B+27}" text-anchor="middle">${fmt(x)}</text>`;}
  out+=`<path d="M${L} ${T}V${H-B}H${W-R}" fill="none" stroke="#a2aeaa"/><text class="axis-label" x="${L+pw/2}" y="${H-18}" text-anchor="middle">${esc(xLabel)}</text><text class="axis-label" transform="translate(23 ${T+ph/2}) rotate(-90)" text-anchor="middle">${esc(yLabel)}</text>`;
  out+=`<defs><clipPath id="chart-clip"><rect x="${L-1}" y="${T-5}" width="${pw+3}" height="${ph+8}"/></clipPath></defs><g clip-path="url(#chart-clip)">`;
  for(const b of bars){const x=xf(b.lower),x2=xf(b.upper),y=yf(b.y);out+=`<rect x="${x+.5}" y="${y}" width="${Math.max(0,x2-x-1)}" height="${Math.max(0,H-B-y)}" fill="${COLORS.teal}" opacity=".8"><title>${esc(`${fmt(b.lower)}–${fmt(b.upper)}: ${b.count} modes; g=${fmt(b.y)}`)}</title></rect>`;}
  for(const s of series){
    const valid=s.points.filter(p=>Number.isFinite(p.x)&&Number.isFinite(p.y)&&(!xLog||p.x>0)&&(!yLog||p.y>0));
    if(s.line&&valid.length){let path=`M${xf(valid[0].x)},${yf(valid[0].y)}`;for(let i=1;i<valid.length;i++)path+=step?`H${xf(valid[i].x)}V${yf(valid[i].y)}`:`L${xf(valid[i].x)},${yf(valid[i].y)}`;out+=`<path d="${path}" fill="none" stroke="${s.color||COLORS.teal}" stroke-width="${s.width||1.5}" opacity="${s.opacity??1}"/>`;}
    if(s.dots!==false)for(const p of valid)out+=`<circle ${p.mode!==undefined?`data-mode="${p.mode}" tabindex="0" role="button" aria-label="Select mode ${p.mode}"`:''} cx="${xf(p.x)}" cy="${yf(p.y)}" r="${p.selected?5:s.radius||3}" fill="${p.color||s.color||COLORS.teal}" ${p.selected?'stroke="#18282b" stroke-width="1.5"':''}><title>${esc(p.label||`${fmt(p.x)}, ${fmt(p.y)}`)}</title></circle>`;
  }out+='</g>';
  if(legend)out+=`<text class="subtitle" x="${W-R}" y="76" text-anchor="end">${esc(legend)}</text>`;
  return svgWrap(out,title,subtitle);
}

// A Poincaré geodesic is a Euclidean circle orthogonal to the disk boundary.
function geodesic(a,b,cx,cy,scale){
  const cross=a[0]*b[1]-a[1]*b[0],x1=cx+scale*a[0],y1=cy-scale*a[1],x2=cx+scale*b[0],y2=cy-scale*b[1];
  if(Math.abs(cross)<1e-11)return `M${x1},${y1}L${x2},${y2}`;
  const aa=(1+a[0]**2+a[1]**2)/2,bb=(1+b[0]**2+b[1]**2)/2;
  const ox=(aa*b[1]-bb*a[1])/cross,oy=(a[0]*bb-b[0]*aa)/cross,r=Math.sqrt(Math.max(0,ox*ox+oy*oy-1));
  const u=[a[0]-ox,a[1]-oy],v=[b[0]-ox,b[1]-oy],turn=(Math.atan2(v[1],v[0])-Math.atan2(u[1],u[0])+3*Math.PI)%(2*Math.PI)-Math.PI;
  return `M${x1},${y1}A${r*scale},${r*scale} 0 0 ${turn<0?1:0} ${x2},${y2}`;
}
export function lattice(r,{mode=null,arrowScale=1,phase=0,projection='poincare',style='shells'}={}){
  const g=r.patch,cx=400,cy=280,scale=208,weights=mode===null?null:g.z.map((_,i)=>r.eigenvectors[mode].slice(r.dim*i,r.dim*(i+1)).reduce((a,b)=>a+b*b,0));
  const maxw=weights?Math.max(...weights):1,u=mode===null?null:r.eigenvectors[mode],maxu=weights?Math.sqrt(maxw):1;
  // Euclidean patches are drawn to scale inside the same frame, with straight bonds.
  const flat=Boolean(g.flat),fit=flat?.96/(g.extent||1):1,G=patchGeometry(g);
  if(flat)projection='plane';
  const point=i=>{
    if(!u||!phase||r.dim===1)return g.z[i];
    const x=u[2*i],y=u[2*i+1],v=Math.hypot(x,y),mag=Math.tanh(.1*phase*arrowScale*v/(maxu||1));
    if(flat)return [g.z[i][0]+(v?.6*mag*x/v:0),g.z[i][1]+(v?.6*mag*y/v:0)];
    return translate(g.z[i],v?[mag*x/v,mag*y/v]:[0,0]);
  };
  const blue=style==='blue-lines'&&mode===null,project=i=>flat?point(i).map(x=>x*fit):diskPoint(point(i),projection);
  let out=`<defs><marker id="vector-tip" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="4" markerHeight="4" orient="auto-start-reverse"><path d="M0 0L8 4L0 8Z" fill="${COLORS.ink}"/></marker><clipPath id="disk-clip"><circle cx="${cx}" cy="${cy}" r="${scale}"/></clipPath></defs><circle cx="${cx}" cy="${cy}" r="${scale}" fill="${blue||flat?'white':'#f7faf8'}" stroke="${flat?'none':blue?'#2635df':'#a3b9b4'}" stroke-width="1.2"/><g clip-path="url(#disk-clip)">`;
  for(const[i,j]of g.edges){
    const a=project(i),b=project(j),path=projection!=='poincare'?`M${cx+scale*a[0]},${cy-scale*a[1]}L${cx+scale*b[0]},${cy-scale*b[1]}`:geodesic(a,b,cx,cy,scale);
    out+=`<path data-bond="${i}-${j}" d="${path}" fill="none" stroke="${blue?'#1825f5':mode===null?'#769b96':'#b7c8c2'}" stroke-width="1.1"/>`;
  }
  for(let i=0;i<g.z.length;i++){
    const z=project(i),x=cx+scale*z[0],y=cy-scale*z[1],w=weights?weights[i]:0;
    const color=weights?blend(Math.sqrt(w/(maxw||1))):g.boundary[i]?COLORS.orange:COLORS.teal;
    if(!blue)out+=`<circle cx="${x}" cy="${y}" r="${g.z.length>200?2.5:4}" fill="${color}" ${r.config.boundary==='clamped'&&g.boundary[i]?'stroke="#18282b" stroke-width="1.3"':''}><title>${esc(`Site ${i}; layer ${g.layers[i]}; r=${fmt(G.radius(g.z[i]))}; degree ${g.degrees[i]}${weights?`; weight=${fmt(w)}`:''}`)}</title></circle>`;
    if(u&&r.dim===2&&arrowScale){
      const v=flat?[u[2*i]*fit*.45,u[2*i+1]*fit*.45]:diskVector(g.z[i],[u[2*i],u[2*i+1]],projection),dx=v[0]*scale*.44*arrowScale/(maxu||1),dy=-v[1]*scale*.44*arrowScale/(maxu||1);
      out+=`<path d="M${x},${y}l${dx},${dy}" stroke="${COLORS.ink}" stroke-width="1.1" marker-end="url(#vector-tip)"/>`;
    }
  }out+='</g>';
  out+=weights?`<text class="subtitle" x="70" y="505">Color: relative site amplitude, teal (low) to orange (high)</text>`:blue?`<text class="subtitle" x="70" y="505">Blue bonds · ${g.center??'vertex'}-centered · ${projection!=='poincare'?'straight geodesics':'curved geodesics'}</text>`:`<circle cx="232" cy="505" r="4" fill="${COLORS.teal}"/><text class="subtitle" x="244" y="510">Interior</text><circle cx="396" cy="505" r="4" fill="${COLORS.orange}"/><text class="subtitle" x="408" y="510">Outer shell</text>`;
  return svgWrap(out,mode===null?`${flat?'Euclidean':projection==='klein'?'Klein':'Poincaré'} lattice {${g.p},${g.q}}`:`Mode ${mode} · ω = ${fmt(r.modes[mode].omega)}`,`${g.z.length} sites · ${g.edges.length} bonds · ${g.center??'vertex'}-centered · ${r.config.boundary} boundary${r.dim===1?' · scalar':''}`);
}
