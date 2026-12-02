import {matureEquivalent,methodRank,modelRenderable} from './tertiary-core.js?v=0.10.12-r1';
export function modelForSequence(sequence,records=[]){
 const mature=matureEquivalent(sequence);if(!mature)return null;
 const rank=r=>(modelRenderable(r)?20:0)+methodRank(r.structure_method);
 return records.filter(r=>r.sequence===mature).sort((a,b)=>rank(b)-rank(a))[0]||null;
}
export function validateAction(raw){
 if(!raw||typeof raw!=='object'||Array.isArray(raw))throw Error('需要明确的工作台操作');
 const shape={inspect:[],refresh:[],mutationReference:['ids','reference'],view:['value'],select:['id'],visibility:['id','visible'],reference:['id'],overlay:['ids','reference'],fit:['value'],focus:['index'],ghost:['id'],opacity:['value'],otherDetails:['value'],highlight:['target','value'],overview:[],generate:['ids','target'],queue:['value'],export:[]};
 const keys=shape[raw.type];if(!keys||Object.keys(raw).some(k=>k!=='type'&&!keys.includes(k)))throw Error('不支持的工作台操作或字段');
 const id=v=>typeof v==='string'&&/^[\p{L}\p{N}_ .:+-]{1,120}$/u.test(v);
 if(raw.type==='mutationReference'&&(!Array.isArray(raw.ids)||raw.ids.length<1||raw.ids.length>128||new Set(raw.ids).size!==raw.ids.length||!raw.ids.every(id)||!id(raw.reference)))throw Error('需要当前任务的样本列表和参考名称');
 if(keys.includes('id')&&!id(raw.id))throw Error('无效的序列或模型名称');
 if(raw.type==='overlay'&&(!Array.isArray(raw.ids)||raw.ids.length<1||raw.ids.length>8||new Set(raw.ids).size!==raw.ids.length||!raw.ids.every(id)||raw.reference!==undefined&&!id(raw.reference)))throw Error('请选择1–8条不重复的模型');
 if(raw.type==='generate'&&(raw.target!==undefined&&raw.target!=='missing'||raw.ids!==undefined&&(!Array.isArray(raw.ids)||raw.ids.length<1||raw.ids.length>128||new Set(raw.ids).size!==raw.ids.length||!raw.ids.every(id))||raw.target!==undefined&&raw.ids!==undefined))throw Error('生成需要 ids 列表或 target=missing');
 if(raw.type==='queue'&&!['status','pause','resume','cancel'].includes(raw.value))throw Error('无效的队列操作');
 if(raw.type==='view'&&!['structure','tertiary','comparison','features','provenance'].includes(raw.value))throw Error('无效的结果视图');
 if(raw.type==='fit'&&!['body','flanks','full'].includes(raw.value))throw Error('无效的叠合范围');
 if(raw.type==='focus'&&(!Number.isInteger(raw.index)||raw.index<1||raw.index>510))throw Error('输入序号超出范围');
 if(raw.type==='opacity'&&(!Number.isFinite(raw.value)||raw.value<0||raw.value>1))throw Error('不透明度须为0–1');
 if(['visibility','otherDetails','highlight'].includes(raw.type)&&typeof raw[raw.type==='visibility'?'visible':'value']!=='boolean')throw Error('需要明确的开关值');
 if(raw.type==='highlight'&&!['mutations','anticodon','cca'].includes(raw.target))throw Error('无效的高亮类型');
 return structuredClone(raw);
}
export function contextIdentity(value){return !!value&&/^[0-9a-f]{32}$/.test(value.job_id)&&/^[0-9a-f]{64}$/.test(value.context_sha256);}
export async function executeStudioAction(raw,{identity,getIdentity,handlers}){
 const same=()=>{const current=getIdentity();if(!current||current.job_id!==identity.job_id||current.context_sha256!==identity.context_sha256)throw Error('任务上下文已变化，操作未确认');};
 same();const action=validateAction(raw),handler=handlers[action.type];if(!handler)throw Error('当前视图不支持此操作');const result=await handler(action);same();return result;
}
export function analysisTargetSelection(selection,id){return {...selection,visible:[...selection.visible],active:selection.visible.includes(id)?id:selection.active};}
export function activeStudioFrame(dialog,main,expanded){return dialog?.open?expanded:main;}
export function splitGeometry(size,ratio=.3,minFirst=140,minSecond=180,gap=8){
 size=Math.max(0,Number.isFinite(size)?Math.round(size):0);gap=Math.min(gap,size);const total=size-gap,scale=Math.min(1,total/(minFirst+minSecond||1)),lo=minFirst*scale,hi=total-minSecond*scale;
 const first=Math.round(Math.max(lo,Math.min(hi,total*(Number.isFinite(ratio)?ratio:.3))));return {first,second:total-first,gap};
}
export function visualControlWidth(width,value=width*.3){const total=Math.max(0,width-8);return splitGeometry(width,value/Math.max(1,total),140,200).first;}
export function installDockSplit(container,{key,axis='x',variable='--studio-controls-width',fraction=.28,minFirst=140,minSecond=180,label='调整分区大小'}={}){
 const divider=document.createElement('div');divider.className=axis==='x'?'studio-column-divider':'studio-row-divider';divider.tabIndex=0;divider.setAttribute('role','separator');divider.setAttribute('aria-orientation',axis==='x'?'vertical':'horizontal');divider.setAttribute('aria-label',label);divider.title='拖动调整 · 双击恢复默认';container.insertBefore(divider,container.lastElementChild);
 let preferred=fraction,drag=null;try{const saved=JSON.parse(localStorage.getItem(key)||'null');if(saved?.version===2&&Number.isFinite(saved.fraction))preferred=saved.fraction;}catch{}
 const extent=()=>axis==='x'?container.clientWidth:container.clientHeight;
 function apply(){const size=extent();if(size<10)return splitGeometry(size,preferred,minFirst,minSecond);const g=splitGeometry(size,preferred,minFirst,minSecond);container.style.setProperty(variable,g.first+'px');divider.setAttribute('aria-valuenow',g.first);divider.setAttribute('aria-valuemin',0);divider.setAttribute('aria-valuemax',size-g.gap);container.dispatchEvent(new CustomEvent('studio-resize'));return g;}
 function save(){try{localStorage.setItem(key,JSON.stringify({version:2,fraction:preferred}));}catch{}}
 divider.onpointerdown=e=>{drag={point:axis==='x'?e.clientX:e.clientY,size:apply().first};divider.setPointerCapture(e.pointerId);e.preventDefault();};
 divider.onpointermove=e=>{if(!drag)return;const delta=(axis==='x'?e.clientX:e.clientY)-drag.point;preferred=Math.max(0,Math.min(1,(drag.size+delta)/Math.max(1,extent()-8)));apply();};divider.onpointerup=()=>{drag=null;save();};divider.onpointercancel=()=>{drag=null;};
 divider.onkeydown=e=>{const negative=axis==='x'?'ArrowLeft':'ArrowUp',positive=axis==='x'?'ArrowRight':'ArrowDown';if([negative,positive].includes(e.key)){e.preventDefault();preferred=Math.max(0,Math.min(1,(apply().first+(e.key===positive?1:-1)*(e.shiftKey?40:10))/Math.max(1,extent()-8)));apply();save();}};
 const reset=()=>{preferred=fraction;apply();save();};divider.ondblclick=reset;const observer=new ResizeObserver(apply);observer.observe(container);const destroy=()=>observer.disconnect();window.addEventListener('pagehide',destroy,{once:true});apply();return {divider,reset,refresh:apply,destroy};
}
export function installVisualColumns(container,key){return installDockSplit(container,{key,fraction:.22,minFirst:190,label:'调整设置区与主图宽度'});}
