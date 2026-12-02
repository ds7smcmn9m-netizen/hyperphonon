// Optional, dependency-free single-file edition for direct local opening.
// The GitHub Pages site uses index.html and the source modules as-is.
import fs from 'node:fs';
import path from 'node:path';
import {fileURLToPath} from 'node:url';
const root=path.dirname(fileURLToPath(import.meta.url));
const read=name=>fs.readFileSync(path.join(root,name),'utf8');
const names=['physics','control','plots','export','moment-reference','paper-reference','moments','cheng','analysis-ui','app'];
const sources=Object.fromEntries(names.map(name=>[name,read(`js/${name}.js`)]));
const urls={};
function moduleURL(name){if(urls[name])return urls[name];const source=sources[name].replace(/from '\.\/([\w-]+)\.js'/g,(_,n)=>`from '${moduleURL(n)}'`);return urls[name]='data:text/javascript;base64,'+Buffer.from(source).toString('base64');}
const worker=read('js/worker.js').replace(/from '\.\/([\w-]+)\.js'/g,(_,n)=>`from '${moduleURL(n)}'`);
for(const name of ['app','analysis-ui'])sources[name]=`const offlineWorkerURL=URL.createObjectURL(new Blob([${JSON.stringify(worker)}],{type:'text/javascript'}));\n`+sources[name].replace("new URL('./worker.js',import.meta.url)",'offlineWorkerURL');
const imports={};for(const name of names){const source=sources[name].replace(/from '\.\/([\w-]+)\.js'/g,(_,n)=>`from 'hyperphonon-${n}'`);imports[`hyperphonon-${name}`]='data:text/javascript;base64,'+Buffer.from(source).toString('base64');}
const scripts=`<script type="importmap">${JSON.stringify({imports})}</script><script type="module">import 'hyperphonon-app';</script>`;
const html=read('index.html').replace('<link rel="stylesheet" href="./style.css">',`<style>${read('style.css')}</style>`).replace('<script type="module" src="./js/app.js"></script>',scripts).replace('href="./" class="brand"','href="#laboratory" class="brand"');
fs.writeFileSync(path.join(root,'offline.html'),html);console.log('Created offline.html (no network requests or server needed).');
