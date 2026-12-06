import {loadSite,reconstruct} from './kernel.js';

let data,latest;
self.onmessage=async({data:message})=>{
  try {
    if(message.type==='initialize') {
      // app.js is the single authority for URL parsing; it selects the active
      // initial family in its first compute while controls are still locked.
      data=await loadSite(new URL('./',import.meta.url),null);
      // Preserve the public common/colorimetry API without cloning the new
      // worker-only geometry dictionary onto the UI thread.
      const common=Object.fromEntries(['radius','wave','reference','cie','rgbMatrix','referenceXYZ']
        .map(name=>[name,data.common[name].slice()]));
      self.postMessage({type:'ready',manifest:data.manifest,common});
      return;
    }
    if(message.type!=='compute'||!data)throw new Error('Worker is not initialized');
    latest=message.id;
    const start=performance.now();
    const field=await reconstruct(data,message.parameters,
      family=>self.postMessage({type:'loading',id:message.id,family}),()=>message.id===latest);
    if(!field)return; // A superseded cold load may cache, but never recompute.
    const compute=performance.now()-start;
    self.postMessage({type:'field',id:message.id,parameters:message.parameters,field,compute},
      Object.values(field).map(a=>a.buffer));
  } catch(error) {
    self.postMessage({type:'error',id:message.id,error:error.message});
  }
};
