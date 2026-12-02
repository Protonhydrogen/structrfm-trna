const make=(tag,text)=>{const n=document.createElement(tag);if(text!==undefined)n.textContent=text;return n;};
const button=text=>{const n=make('button',text);n.type='button';return n;};
export function installQueueView({state,api,notice}){
 const app=document.querySelector('.app'),panel=make('aside'),open=button('三维队列'),head=make('header'),close=button('关闭'),summary=make('p'),policy=make('p'),actions=make('div'),list=make('div'),status=make('p');
 panel.id='tertiary-queue-panel';panel.className='tertiary-queue-panel';panel.hidden=true;panel.setAttribute('aria-label','后台三维队列');open.id='open-tertiary-queue';open.setAttribute('aria-expanded','false');open.setAttribute('aria-controls',panel.id);summary.className='queue-summary';policy.className='queue-policy';actions.className='queue-actions';list.className='queue-items';status.setAttribute('role','status');
 head.append(make('strong','后台三维队列'),close);panel.append(head,summary,policy,actions,status,list);app.append(panel);document.querySelector('.focus-more>div').prepend(open);
 const batch=button('生成本任务待完成三维'),libraryBatch=button('批量生成待完成三维');libraryBatch.className='studio-generate';document.querySelector('.studio-library').append(libraryBatch);actions.append(batch);
 const controls={};for(const [action,label]of [['pause','暂停待处理'],['resume','继续队列'],['cancel','取消未完成'],['status','刷新']]){const b=button(label);controls[action]=b;b.onclick=()=>operate(action);actions.append(b);}
 let data=null,timer=null,busy=false,currentKey='';
 const identity=()=>({job_id:state.job?.id,context_sha256:state.job?.input_sha256}),key=()=>state.job?.id+':'+state.job?.input_sha256;
 function show(value){panel.hidden=!value;open.setAttribute('aria-expanded',String(value));if(value){document.querySelector('.focus-more').open=false;refresh();}}
 open.onclick=()=>show(panel.hidden);close.onclick=()=>show(false);libraryBatch.onclick=()=>{show(true);generate();};batch.onclick=generate;
 document.addEventListener('keydown',e=>{if(e.key==='Escape')show(false)});
 function paint(){
  open.disabled=libraryBatch.disabled=!state.job;
  if(!data){summary.textContent=state.job?'读取队列…':'请先打开分析任务';return;}
  const c=data.counts,q=data.queue;summary.textContent='本任务 · 完成 '+c.completed+' · 候选 '+(c.candidate||0)+' · 运行 '+(c.running+c.cancelling)+' · 等待 '+c.queued+' · 失败 '+(c.failed+c.invalid);
  open.textContent='三维队列'+(c.queued+c.running?' · '+(c.queued+c.running):'');
  policy.textContent='后台持续处理，可关闭面板。GPU 几何预测 1 路；CPU 折叠按资源最多 2 路。暂停会让正在运行的阶段结束。'+(q?.error?' 调度状态：'+q.error:'');
  list.replaceChildren();const seen=new Set();for(const item of data.items){if(seen.has(item.id))continue;seen.add(item.id);const row=make('div');row.append(make('strong',item.sample_id),make('span',({completed:'已完成',candidate:'候选·质检警告',queued:item.paused?'已暂停':'等待中',running:item.phase==='geometry'?'几何预测中':'折叠中',cancelling:'取消中',cancelled:'已取消',failed:'失败',invalid:'校验失败'})[item.status]||item.status));if(item.error)row.append(make('small',item.error));list.append(row);}
 }
 async function refresh(){clearTimeout(timer);if(busy){timer=setTimeout(refresh,1000);return;}if(!state.job){data=null;paint();timer=setTimeout(refresh,3000);return;}const wanted=key();busy=true;try{const incoming=await api('api/tertiary/queue',{...identity(),action:'status'});if(key()!==wanted)return;data=incoming;currentKey=wanted;status.textContent='';paint();}catch(e){if(key()===wanted)status.textContent='队列状态暂不可用，正在重试：'+e.message;}finally{busy=false;timer=setTimeout(refresh,data?.counts&&(data.counts.running||data.counts.queued)?5000:15000);}}
 async function generate(){if(!state.job||batch.disabled)return;batch.disabled=libraryBatch.disabled=true;const wanted=key();try{const result=await api('api/tertiary/batch',{...identity(),target:'missing'});if(key()!==wanted)return;data=result;paint();status.textContent='已接收 '+result.requested_unique+' 条唯一序列；已完成结构自动复用。'+(result.skipped.length?' '+result.skipped.length+' 条不符合输入要求，已跳过。':'');}catch(e){status.textContent=e.message;notice(e.message);}finally{batch.disabled=libraryBatch.disabled=false;clearTimeout(timer);timer=setTimeout(refresh,2000);}}
 async function operate(action){if(!state.job)return;controls[action].disabled=true;const wanted=key();try{const incoming=await api('api/tertiary/queue',{...identity(),action});if(key()!==wanted)return;data=incoming;paint();status.textContent=({pause:'已暂停本任务后续阶段。',resume:'已恢复本任务队列。',cancel:'已取消本任务未完成结构。'})[action]||'';}catch(e){status.textContent=e.message;}finally{controls[action].disabled=false;}}
 const observer=new MutationObserver(()=>{if(key()!==currentKey&&!busy){data=null;refresh();}});observer.observe(document.querySelector('#job-title'),{childList:true,characterData:true,subtree:true});
 window.addEventListener('pagehide',()=>{clearTimeout(timer);observer.disconnect()},{once:true});refresh();return {refresh,show,get state(){return data;}};
}
