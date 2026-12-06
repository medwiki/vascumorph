'use strict';
// Worker owns Python, DICOM file handles, arrays, masks and routes. No upload API.
let runtime, run, files=[], active=false, boot;
const report=(value,stage)=>postMessage({type:'progress',value,stage});
const reader=new FileReaderSync();
function readLocal(i){
  const f=files[i]; if(!f||f.size===0)throw Error('Unsupported DICOM file size');
  return new Uint8Array(reader.readAsArrayBuffer(f));
}
async function initialize(){
  report(1,'Loading browser computation runtime');
  // Only the small manifest is fetched each time; changed manifests get new URLs.
  const response=await fetch('/runtime/manifest.json',{cache:'no-store'});
  if(!response.ok)throw Error('Runtime manifest unavailable');
  const generation=response.headers.get('X-Angio-Runtime');
  if(!/^[0-9a-f]{64}$/.test(generation||''))throw Error('Runtime cache version missing; update server.py and check reverse proxy headers');
  const manifest=await response.json();
  const base=new URL('/runtime/'+generation+'/',self.location.href);
  importScripts(new URL('pyodide.js',base).href);
  runtime=await loadPyodide({indexURL:base.href});
  await runtime.loadPackage(['numpy','scipy','scikit-image','pillow'],{messageCallback:msg=>report(5,String(msg)),errorCallback:msg=>report(5,String(msg))});
  // Pure Python DICOM fallback, hosted with the same static runtime.
  if(manifest.pydicom)await runtime.loadPackage(new URL(manifest.pydicom,base).href);
  runtime.FS.mkdirTree('/home/pyodide');
  for(const name of ['dicomio','regularize','branches','engine','browser_bridge']){
    const response=await fetch('/py/'+name+'.py'); if(!response.ok)throw Error('Missing browser engine module '+name);
    // Only application code goes into Emscripten MEMFS. No patient data files.
    runtime.FS.writeFile('/home/pyodide/'+name+'.py',await response.text());
  }
  runtime.globals.set('readLocalFile',readLocal);runtime.globals.set('reportProgress',report);
  runtime.runPython(`import sys, os\nsys.dont_write_bytecode=True\nsys.path.insert(0,'/home/pyodide')\nfrom browser_bridge import BrowserEngine\ndef _read_local(i):\n    return bytes(readLocalFile(i).to_py())\n_bridge=BrowserEngine(_read_local,reportProgress)\n`);
  run=runtime.runPython('_bridge.run');
  // All modules/packages loaded before file selection. Disable common network
  // primitives for the rest of this worker's life, in addition to static-only server.
  const deny=()=>{throw Error('Network disabled after browser runtime initialization')};
  self.fetch=deny;self.XMLHttpRequest=deny;self.WebSocket=deny;self.EventSource=deny;self.importScripts=deny;
  report(100,'Browser computation ready');
}
self.onmessage=async({data:m})=>{
  if(!m||typeof m.id!=='number')return;
  // Messages are sequential on the worker thread; init may yield before completion.
  if(active){postMessage({id:m.id,error:'Worker busy'});return}
  active=true;
  try{
    if(!boot)boot=initialize();await boot;
    if(m.op==='init'){postMessage({id:m.id,result:true});return}
    let d=m.data||{};
    if(m.op==='open'&&m.files){files=m.files;d={count:files.length};}
    const out=run(m.op,JSON.stringify(d));
    if(typeof out==='string'){
      let result=JSON.parse(out);
      // Retain File references for subsequent series selection and retry.
      postMessage({id:m.id,result});
    }else{
      try{
        const bytes=out instanceof Uint8Array?out:out.toJs();
        // Transfer an independent buffer, never the WebAssembly heap itself.
        const buffer=bytes.buffer.slice(bytes.byteOffset,bytes.byteOffset+bytes.byteLength);
        postMessage({id:m.id,result:buffer},[buffer]);
      }finally{out.destroy?.()}
    }
  }catch(e){const message=String(e.message||e).trim();const last=message.split('\n').filter(x=>x.trim()).pop()||message;postMessage({id:m.id,error:last.slice(0,500)})}
  finally{active=false}
};
