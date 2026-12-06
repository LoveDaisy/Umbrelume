import {checkParameters,draw,pixelMap,sample} from './kernel.js';

const $=id=>document.getElementById(id);
const canvas=$('moon'),ctx=canvas.getContext('2d',{willReadFrequently:true});
const worker=new Worker(new URL('./worker.js',import.meta.url),{type:'module'});
const defaults={preset:'opac',du:300,aod:.013,rh:.5,ev:8,x_m:2860000,y_m:0};
const state={...defaults};
let fromWonderloom=false,urlSyncEnabled=false,urlTimer;
let manifest,common,field,map,mapDirty=false,active=null,pending=null,sequence=0,latest=0,fatal=false;
let readyResolve,readyReject;
const ready=new Promise((resolve,reject)=>{readyResolve=resolve;readyReject=reject;});
// Initialization errors are displayed, not silently replaced with stale data.
ready.catch(()=>{});
const timing=[];

function fail(message) {
  fatal=true;
  $('status').textContent=`无法计算：${message}。请重新加载；若问题持续，请核对资产与浏览器支持。`;
  $('status').classList.add('error');
  $('controls').disabled=true;
  for(const item of [active,pending])item?.reject(new Error(message));
  active=pending=null;readyReject(new Error(message));worker.terminate();
}

function checkDisplay(next) {
  const limit=9000000-manifest.moon_radius_m;
  if(!Number.isFinite(next.ev)||next.ev<-4||next.ev>20||!Number.isFinite(next.x_m)||!Number.isFinite(next.y_m)||Math.hypot(next.x_m,next.y_m)>limit+1e-6)throw new Error('Display parameters outside supported domain');
}

function readUrl() {
  const params=new URLSearchParams(window.location.search);
  fromWonderloom=params.get('from')==='wonderloom';
  $('wonderloom-return').hidden=!fromWonderloom;
  const number=key=>{
    const text=params.get(key)?.trim()??'';
    return /^[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?$/i.test(text)?Number(text):NaN;
  };
  for(const key of ['preset','du','aod','rh']) {
    if(!params.has(key))continue;
    // Retain inactive AOD/RH for a later OPAC switch. The kernel's fixed presets
    // ignore them, exactly as for demo.update; they never scale a calibrated event.
    let value=key==='preset'?params.get(key):number(key);
    // RH accepts either 50..99 percent or .50...99 fraction; URLs emit percent.
    if(key==='rh'&&value>=50&&value<=99)value/=100;
    const candidate={...state,[key]:value};
    try {checkParameters(manifest,candidate);state[key]=value;} catch {/* Ignore invalid URL input. */}
  }
  const ev=number('ev');
  try {checkDisplay({...state,ev});state.ev=ev;} catch {/* Keep the default exposure. */}
  const position={x_m:state.x_m,y_m:state.y_m},limit=9000000-manifest.moon_radius_m;
  for(const [key,param] of [['x_m','x_km'],['y_m','y_km']]) {
    const value=number(param)*1000;
    if(Number.isFinite(value)&&Math.abs(value)<=limit)position[key]=value;
  }
  // A jointly out-of-disk pair falls back together; never clamp a shared experiment.
  try {checkDisplay({...state,...position});Object.assign(state,position);} catch {/* Keep default position. */}
}

function syncUrl() {
  if(!urlSyncEnabled)return;
  clearTimeout(urlTimer);
  urlTimer=setTimeout(()=>{
    const params=new URLSearchParams();
    if(fromWonderloom)params.set('from','wonderloom');
    for(const key of ['preset','du','aod','rh','ev','x_m','y_m']) {
      if(state[key]===defaults[key])continue;
      const name=key==='x_m'?'x_km':key==='y_m'?'y_km':key;
      const value=key==='rh'?state[key]*100:key.endsWith('_m')?state[key]/1000:state[key];
      params.set(name,String(value));
    }
    const url=new URL(window.location.href);url.search=params.toString();
    history.replaceState(history.state,'',url);
  },250);
}

function labels() {
  for(const key of ['du','aod','rh','ev']) {
    const value=state[key],sliderValue=key==='aod'?Number((value*1000).toPrecision(15)):key==='rh'?Number((value*100).toPrecision(15)):value;
    // URL/API precision is not restricted to slider steps. Show it faithfully;
    // a subsequent slider gesture returns to that control's normal UI step.
    $(key).step=Number(sliderValue.toFixed(key==='ev'?1:0))===sliderValue?(key==='ev'?'.1':'1'):'any';
    $(key).value=sliderValue;
    $(`${key}-value`).textContent=key==='du'?`${value} DU`:key==='aod'?(Number(value.toFixed(3))===value?value.toFixed(3):String(value)):key==='rh'?`${sliderValue}%`:`${value>=0?'+':''}${value} EV`;
  }
  $('preset').value=state.preset;
  const preset=manifest?.presets[state.preset],scalable=state.preset==='opac'||state.preset==='opac-ft';
  $('aod').disabled=!scalable;
  $('rh').disabled=!scalable||state.aod===0;
  $('identity').classList.toggle('fitted',preset?.kind==='calibrated');
  $('identity').textContent=preset?.kind==='calibrated'?'已拟合，非物理先验。固定事件校准态，不接受 AOD / RH 覆盖。':
    state.preset==='none'?'分子大气反事实，无气溶胶。臭氧仍独立可调。':
    state.aod===0?'精确零态：FT 与平流层气溶胶均关闭。':
    state.preset==='opac-ft'?'固定文献先验；湿度只缩放 FT 幅度。此反事实不含平流层气溶胶。':
    '固定文献先验；湿度只缩放 FT 幅度。平流层背景独立保持 0.005。';
  $('position').textContent=`月心距影轴 ${(Math.hypot(state.x_m,state.y_m)/1000).toFixed(0)} km`;
  $('moon-marker').setAttribute('cx',state.x_m/1000);
  $('moon-marker').setAttribute('cy',state.y_m/1000);
}

function readout() {
  if(!field||!document.querySelector('.readout').open)return;
  const r=Math.hypot(state.x_m,state.y_m),t=sample(field.transmission,common.radius,r,81),y=sample(field.relativeY,common.radius,r,1)[0];
  $('photometry').textContent=`月心相对明视觉照度 Eᵥ / Fᵥ = ${y.toExponential(5)}；数值是径向场的线性插值，不含显示曝光。`;
  $('spectra').replaceChildren(...Array.from(common.wave,(wave,i)=>{
    const tr=document.createElement('tr');
    for(const text of [wave.toFixed(0),(t[i]*common.reference[i]).toExponential(6),t[i].toExponential(6)]) {
      const td=document.createElement('td');td.textContent=text;tr.append(td);
    }
    return tr;
  }));
}

function paint() {
  if(!field)return;
  const start=performance.now();
  if(!map||mapDirty){map=pixelMap(common.radius,manifest.moon_radius_m,state.x_m,state.y_m,560,map);mapDirty=false;}
  draw(ctx,field.rgb,map,state.ev);
  readout();
  return performance.now()-start;
}

function dispatch() {
  // A cold download must not head-of-line-block newer cached-family work.
  // The obsolete load can finish and populate the worker cache; its id is no
  // longer active, so neither its result nor its error can replace current UI.
  if(active?.loading&&pending) {
    active.resolve({superseded:true,id:active.id});active=null;
  }
  if(active||!pending||fatal)return;
  active=pending;pending=null;
  $('status').textContent='';
  worker.postMessage({type:'compute',id:active.id,parameters:active.parameters});
}

function update(parameters={}) {
  const start=performance.now();
  if(!manifest||fatal)return Promise.reject(new Error('Demo is not ready'));
  if(Object.keys(parameters).some(key=>!['preset','du','aod','rh'].includes(key)))throw new Error('Unknown physical parameter');
  const merged={preset:state.preset,du:state.du,aod:state.aod,rh:state.rh,...parameters};
  checkParameters(manifest,merged);
  Object.assign(state,merged);labels();syncUrl();
  const id=++sequence;latest=id;
  // Bounded queue: one executing request and one latest pending request.
  if(pending)pending.resolve({superseded:true,id:pending.id});
  const promise=new Promise((resolve,reject)=>{pending={id,parameters:merged,start,resolve,reject};});
  dispatch();return promise;
}

function display(values={}) {
  const next={...state,...values};
  checkDisplay(next);
  if(state.x_m!==next.x_m||state.y_m!==next.y_m)mapDirty=true;
  state.ev=next.ev;state.x_m=next.x_m;state.y_m=next.y_m;
  labels();syncUrl();return paint();
}

worker.onerror=event=>fail(event.message);
worker.onmessage=({data:message})=>{
  if(message.type==='error'){
    if(message.id===undefined||message.id===active?.id)fail(message.error);
    return;
  }
  if(message.type==='loading'){
    if(message.id===active?.id) {
      active.loading=true;$('status').textContent='正在加载并校验所需预设数据…';dispatch();
    }
    return;
  }
  if(message.type==='ready') {
    manifest=message.manifest;common=message.common;
    readUrl();
    $('preset').replaceChildren(...Object.entries(manifest.presets).map(([key,preset])=>{
      const option=document.createElement('option');option.value=key;
      option.textContent=key==='opac'?'OPAC 双层文献先验':key==='opac-ft'?'OPAC 仅自由对流层':key==='none'?'分子大气（无气溶胶）':`${preset.provenance.event}（已拟合）`;
      return option;
    }));
    const [umbra,penumbra]=manifest.boundaries_m.map(x=>x/1000);
    $('umbra').setAttribute('r',umbra);$('penumbra').setAttribute('r',penumbra);
    $('umbra-label').setAttribute('y',-umbra-350);$('penumbra-label').setAttribute('y',-penumbra-350);
    $('version').textContent=`模型 v${manifest.software_version}；资产 schema ${manifest.schema_version}；${(manifest.data_bytes/2**20).toFixed(2)} MiB。共享数据与当前预设加载后开放交互，其他预设按需校验并缓存。`;
    map=pixelMap(common.radius,manifest.moon_radius_m,state.x_m,state.y_m);
    update().then(()=>{urlSyncEnabled=true;$('controls').disabled=false;labels();readyResolve();}).catch(error=>fail(error.message));
    return;
  }
  if(message.type!=='field'||!active||message.id!==active.id)return;
  const request=active;active=null;
  if(message.id===latest) {
    field=message.field;
    const drawTime=paint(),total=performance.now()-request.start;
    const measurement={compute:message.compute,draw:drawTime,total,communication:Math.max(0,total-message.compute-drawTime),parameters:request.parameters};
    timing.push(measurement);if(timing.length>250)timing.shift();
    $('status').textContent='';
    request.resolve({superseded:false,id:message.id,timing:measurement});
  } else request.resolve({superseded:true,id:message.id});
  dispatch();
};

for(const key of ['preset','du','aod','rh'])$(key).addEventListener('input',()=>{
  if(key!=='preset')$(key).step='1';
  const value=key==='preset'?$(key).value:Number($(key).value)/(key==='aod'?1000:key==='rh'?100:1);
  update({[key]:value}).catch(error=>fail(error.message));
});
$('ev').addEventListener('input',()=>{$('ev').step='.1';display({ev:Number($('ev').value)});});
$('reset').addEventListener('click',()=>{
  const {preset,du,aod,rh,ev,x_m,y_m}=defaults;
  display({ev,x_m,y_m});
  update({preset,du,aod,rh}).catch(error=>fail(error.message));
});
document.querySelector('.readout').addEventListener('toggle',readout);

function move(x,y) {
  if(!manifest||fatal)return;
  const limit=9000000-manifest.moon_radius_m,length=Math.hypot(x,y),scale=length>limit?limit/length:1;
  display({x_m:x*scale,y_m:y*scale});
}
for(const element of [canvas,$('navigator')]) {
  let drag;
  element.addEventListener('pointerdown',event=>{
    if(!manifest||fatal)return;
    event.preventDefault();element.focus();element.setPointerCapture(event.pointerId);
    drag={px:event.clientX,py:event.clientY,x:state.x_m,y:state.y_m};
    if(element!==canvas) {
      const rect=element.getBoundingClientRect();
      move(((event.clientX-rect.left)/rect.width*19000-9500)*1000,((event.clientY-rect.top)/rect.height*19000-9500)*1000);
      drag={px:event.clientX,py:event.clientY,x:state.x_m,y:state.y_m};
    }
  });
  element.addEventListener('pointermove',event=>{
    if(!drag)return;
    const scale=element===canvas?18000000/element.clientWidth:19000000/element.clientWidth;
    move(drag.x+(event.clientX-drag.px)*scale,drag.y+(event.clientY-drag.py)*scale);
  });
  for(const type of ['pointerup','pointercancel','lostpointercapture'])element.addEventListener(type,()=>{drag=null;});
  element.addEventListener('keydown',event=>{
    const direction={ArrowLeft:[-1,0],ArrowRight:[1,0],ArrowUp:[0,-1],ArrowDown:[0,1]}[event.key];
    if(!direction||!manifest)return;
    event.preventDefault();const step=event.shiftKey?500000:50000;
    move(state.x_m+direction[0]*step,state.y_m+direction[1]*step);
  });
}

// The validation harness exercises this same application/worker/canvas path;
// these are inspectable results, not an alternative test-only implementation.
window.demo={ready,update,display,get state(){return {...state};},get field(){return field;},
  get manifest(){return manifest;},get common(){return common;},get timing(){return timing.slice();},
  get queue(){return {active:active?.id??null,pending:pending?.id??null,latest};}};
worker.postMessage({type:'initialize'});
