'use strict';
// This cache contains ONLY versioned, server-provided runtime software assets.
// Never handle a DICOM, patient image, worker message, result, or export.
const CACHE='virtual-angioscopy-runtime-v1';
const VERSIONED=/^\/runtime\/([0-9a-f]{64})\/[A-Za-z0-9_.+-]+$/;
self.addEventListener('install',event=>event.waitUntil(self.skipWaiting()));
self.addEventListener('activate',event=>event.waitUntil(self.clients.claim()));
self.addEventListener('fetch',event=>{
  const req=event.request,u=new URL(req.url);
  const match=VERSIONED.exec(u.pathname);
  if(req.method!=='GET'||u.origin!==self.location.origin||u.search||!match||req.headers.has('Range'))return;
  const key=new Request(u.href,{method:'GET',credentials:'same-origin'});
  event.respondWith((async()=>{
    let cache;
    try{
      cache=await caches.open(CACHE);
      const hit=await cache.match(key);
      if(hit&&hit.ok&&hit.headers.get('X-Angio-Runtime')===match[1])return hit;
    }catch(_){/* Cache denied or quota exhausted: normal HTTP cache still applies. */}
    const response=await fetch(req);
    if(cache&&response.ok&&response.status===200&&!response.redirected&&response.headers.get('X-Angio-Runtime')===match[1]){
      try{event.waitUntil(cache.put(key,response.clone()).catch(()=>{}))}catch(_){/* optional persistence */}
    }
    return response;
  })());
});
