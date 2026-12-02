export const csv=rows=>rows.map(row=>row.map(v=>{
  const s=v===null||v===undefined?'':String(v);return /[",\r\n]/.test(s)?`"${s.replace(/"/g,'""')}"`:s;
}).join(',')).join('\r\n')+'\r\n';
export function download(data,filename,type='text/csv;charset=utf-8'){
  const blob=data instanceof Blob?data:new Blob([data],{type}),url=URL.createObjectURL(blob),a=document.createElement('a');
  a.href=url;a.download=filename;document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),30000);
}
export function crc32(data){let crc=0xffffffff;for(const b of data){crc^=b;for(let k=0;k<8;k++)crc=(crc>>>1)^((crc&1)?0xedb88320:0);}return (crc^0xffffffff)>>>0;}
function be32(a,n,offset){new DataView(a.buffer,a.byteOffset,a.byteLength).setUint32(offset,n,false);}
function chunk(type,data){
  const a=new Uint8Array(12+data.length);be32(a,data.length,0);a.set(new TextEncoder().encode(type),4);a.set(data,8);be32(a,crc32(a.subarray(4,8+data.length)),8+data.length);return a;
}
export function addPngDpi(bytes,dpi){
  const data=new Uint8Array(9);be32(data,Math.round(dpi/0.0254),0);be32(data,Math.round(dpi/0.0254),4);data[8]=1;
  const physical=chunk('pHYs',data),parts=[bytes.subarray(0,8)];let offset=8;
  while(offset<bytes.length){const size=new DataView(bytes.buffer,bytes.byteOffset+offset,4).getUint32(0,false),end=offset+12+size,type=new TextDecoder().decode(bytes.subarray(offset+4,offset+8));
    if(type!=='pHYs')parts.push(bytes.subarray(offset,end));if(type==='IHDR')parts.push(physical);offset=end;
  }return new Blob(parts,{type:'image/png'});
}
export async function png(svg,{width,height,dpi}){
  if(!Number.isInteger(width)||!Number.isInteger(height)||width<400||height<300||width>8000||height>8000||width*height>32000000)throw Error('Choose integer dimensions of 400–8000 × 300–8000 pixels, at most 32 megapixels.');
  const url=URL.createObjectURL(new Blob([svg],{type:'image/svg+xml'})),img=new Image();
  try{await new Promise((resolve,reject)=>{img.onload=resolve;img.onerror=()=>reject(Error('Could not render this SVG figure.'));img.src=url;});
    const canvas=document.createElement('canvas');canvas.width=width;canvas.height=height;const ctx=canvas.getContext('2d');if(!ctx)throw Error('Canvas is unavailable.');
    ctx.fillStyle='white';ctx.fillRect(0,0,width,height);
    const fit=Math.min(width/img.width,height/img.height),w=img.width*fit,h=img.height*fit;ctx.drawImage(img,(width-w)/2,(height-h)/2,w,h);
    const blob=await new Promise(resolve=>canvas.toBlob(resolve,'image/png'));if(!blob)throw Error('PNG rendering exceeded this browser’s memory. Reduce the resolution.');
    return addPngDpi(new Uint8Array(await blob.arrayBuffer()),dpi);
  }finally{URL.revokeObjectURL(url);}
}
// Uncompressed ZIP: no third-party library or CDN is needed for data bundles.
export function zip(files){
  const encoder=new TextEncoder(),local=[],central=[];let offset=0,centralSize=0;
  const write=(a,o,n,bytes=4)=>{const v=new DataView(a.buffer);bytes===2?v.setUint16(o,n,true):v.setUint32(o,n,true);};
  for(const [filename,content] of Object.entries(files)){
    const name=encoder.encode(filename),data=encoder.encode(content),crc=crc32(data),header=new Uint8Array(30+name.length),dir=new Uint8Array(46+name.length);
    write(header,0,0x04034b50);write(header,4,20,2);write(header,6,0x800,2);write(header,14,crc);write(header,18,data.length);write(header,22,data.length);write(header,26,name.length,2);header.set(name,30);
    write(dir,0,0x02014b50);write(dir,4,20,2);write(dir,6,20,2);write(dir,8,0x800,2);write(dir,16,crc);write(dir,20,data.length);write(dir,24,data.length);write(dir,28,name.length,2);write(dir,42,offset);dir.set(name,46);
    local.push(header,data);central.push(dir);offset+=header.length+data.length;centralSize+=dir.length;
  }
  const end=new Uint8Array(22);write(end,0,0x06054b50);write(end,8,central.length,2);write(end,10,central.length,2);write(end,12,centralSize);write(end,16,offset);
  return new Blob([...local,...central,end],{type:'application/zip'});
}
