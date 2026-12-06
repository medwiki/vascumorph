// Service worker event/Cache Storage simulation; actual browser persistence is not asserted.
const fs=require('node:fs'), vm=require('node:vm'), assert=require('node:assert/strict'),path=require('node:path');
const handlers={},stored=new Map();let downloads=0,fail=false,quota=false;
const origin='https://example.test',gen='a'.repeat(64),next='b'.repeat(64),u=origin+'/runtime/'+gen+'/pyodide.asm.wasm';
const ctx={URL,Request,Response, self:{location:{origin},addEventListener:(n,f)=>handlers[n]=f,skipWaiting:async()=>{},clients:{claim:async()=>{}}},caches:{open:async()=>{if(quota)throw Error('quota');return {match:async k=>stored.get(k.url)?.clone(),put:async(k,v)=>stored.set(k.url,v.clone())}}},fetch:async req=>{downloads++;return fail?new Response('error',{status:404}):new Response('runtime',{headers:{'X-Angio-Runtime':new URL(req.url).pathname.split('/')[2]}})}};
vm.runInNewContext(fs.readFileSync(path.join(__dirname,'../static/runtime-cache.js'),'utf8'),ctx);
async function hit(url,opts={}){let p,wait=[];handlers.fetch({request:new Request(url,opts),respondWith:x=>p=x,waitUntil:x=>wait.push(x)});if(!p)return null;let result=await p;await Promise.all(wait);return result}
(async()=>{assert.equal(await(await hit(u)).text(),'runtime');assert.equal(downloads,1);assert.equal(await(await hit(u)).text(),'runtime');assert.equal(downloads,1);assert.equal(stored.size,1);
for(const x of [origin+'/',origin+'/runtime/manifest.json',origin+'/py/dicomio.py',origin+'/api/upload',u+'?q=1','https://other.test/runtime/'+gen+'/x'])assert.equal(await hit(x),null);
assert.equal(await hit(u,{method:'POST',body:'patient'}),null);assert.equal(await hit(u,{headers:{Range:'bytes=0-2'}}),null);
await hit(u.replace(gen,next));assert.equal(downloads,2);assert.equal(stored.size,2);
fail=true;assert.equal((await hit(u.replace('pyodide.asm.wasm','other.whl'))).status,404);assert.equal(stored.size,2);
fail=false;quota=true;assert.equal(await(await hit(u)).text(),'runtime');assert.equal(downloads,4);console.log('PASS cache hit, version invalidation, request exclusions, failed response exclusion, quota fallback (mock service worker)');})().catch(e=>{console.error(e);process.exitCode=1});
