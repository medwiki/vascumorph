'use strict';
// Register a same-origin, runtime-only cache before starting the compute worker.
// Unsupported browsers/private mode fall back to ordinary HTTP caching.
async function prepareRuntimeCache(){
  if(!globalThis.isSecureContext||!navigator.serviceWorker)return;
  const sw=navigator.serviceWorker;
  let timer,listener,finished=false;
  try{
    await Promise.race([(async()=>{
      await sw.register('/runtime-cache.js',{scope:'/',updateViaCache:'none'});
      if(finished)return;
      if(sw.controller?.scriptURL===new URL('/runtime-cache.js',location.href).href)return;
      await new Promise(resolve=>{listener=()=>{if(sw.controller?.scriptURL===new URL('/runtime-cache.js',location.href).href)resolve()};sw.addEventListener('controllerchange',listener);listener()});
    })(),new Promise(resolve=>{timer=setTimeout(resolve,4000)})]);
  }catch(e){console.warn('Runtime Cache Storage unavailable; using HTTP cache',e)}
  finally{finished=true;clearTimeout(timer);if(listener)sw.removeEventListener('controllerchange',listener)}
}
// Serialized, prioritized message transport. No fetch, XHR, or server API.
class BrowserEngineClient {
  constructor(onProgress){this.onProgress=onProgress;this.worker=null;this.pending=null;this.queue=[];this.id=0;this.closed=false;this.starting=false;}
  start(){if(this.worker||this.starting)return;this.starting=true;prepareRuntimeCache().then(()=>{if(this.closed)return;this.worker=new Worker('/worker.js');this.worker.onmessage=({data:m})=>{
    if(m.type==='progress'){this.onProgress(m.value,m.stage);return}
    if(!this.pending||m.id!==this.pending.id)return;
    let p=this.pending;this.pending=null;m.error?p.reject(Error(m.error)):p.resolve(m.result);this.pump();
  };this.worker.onerror=e=>this.fail(Error(e.message||'Browser computation worker failed'));this.worker.onmessageerror=()=>this.fail(Error('Browser message decoding failed'));this.pump();}).catch(e=>this.fail(e)).finally(()=>{this.starting=false});}
  call(op,data={},opts={}){if(this.closed)return Promise.reject(Error('Browser engine closed'));if(opts.signal?.aborted)return Promise.reject(new DOMException('Aborted','AbortError'));this.start();return new Promise((resolve,reject)=>{
    const entry={id:++this.id,op,data,files:opts.files,signal:opts.signal,resolve,reject};
    const abort=()=>{let i=this.queue.indexOf(entry);if(i>=0)this.queue.splice(i,1);reject(new DOMException('Aborted','AbortError'))};
    if(entry.signal){entry.signal.addEventListener('abort',abort,{once:true});entry.resolve=x=>{entry.signal.removeEventListener('abort',abort);resolve(x)};entry.reject=e=>{entry.signal.removeEventListener('abort',abort);reject(e)}}
    // Interactive heavy operations and movement take priority over prefetch.
    if(op==='slice-raw')this.queue.push(entry);else{let i=this.queue.findIndex(q=>q.op==='slice-raw');i<0?this.queue.push(entry):this.queue.splice(i,0,entry)}this.pump();
  })}
  pump(){if(this.pending||this.closed||!this.worker)return;while(this.queue.length){let p=this.queue.shift();if(p.signal?.aborted){p.reject(new DOMException('Aborted','AbortError'));continue}this.pending=p;try{this.worker.postMessage({id:p.id,op:p.op,data:p.data,files:p.files})}catch(e){this.pending=null;p.reject(e);continue}return}}
  fail(err){this.worker?.terminate();this.worker=null;this.closed=true;if(this.pending)this.pending.reject(err);for(const q of this.queue)q.reject(err);this.pending=null;this.queue=[];}
  close(){this.fail(Error('Browser data cleared'))}
}
