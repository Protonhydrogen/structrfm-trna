import {phenotypeMetrics,energyMetrics,comparisonRows,comparisonTsv} from './phenotype-core.js';
export function createPhenotypeView(adapter){
 const {state,notice}=adapter,$=id=>document.getElementById(id),make=(tag,text,cls)=>{const n=document.createElement(tag);if(text!==undefined)n.textContent=text;if(cls)n.className=cls;return n;};
 const panel=make('section',undefined,'phenotype-panel');panel.id='phenotype-panel';panel.setAttribute('aria-label','实验表型与二级结构能量');
 const heading=make('div',undefined,'phenotype-heading'),name=make('strong'),condition=make('span');heading.append(name,condition);const values=make('div',undefined,'phenotype-values');const details=make('details',undefined,'phenotype-details'),label=make('summary','条件、来源与计算定义'),body=make('div');details.append(label,body);panel.append(heading,values,details);document.querySelector('.result-tabs').after(panel);
 let signature='',lastSelection='';const fmt=(value,digits=2)=>value===null||value===undefined?'—':value.toFixed(digits);
 function metric(key,title,value,unit,sub,accent=false){const n=make('div',undefined,'phenotype-metric'+(accent?' phenotype-primary':''));n.dataset.metric=key;const big=make('strong',value);big.append(make('small',unit));n.append(make('span',title),big,make('small',sub));values.append(n)}
 function render(){
  const r=state.result;if(!r){panel.hidden=true;return}panel.hidden=false;const p=phenotypeMetrics(r),e=energyMetrics(r,state.backend,state.reference),key=JSON.stringify([state.job?.id,r.id,state.backend,p,e]);if(signature===key)return;signature=key;
  name.textContent=r.id;condition.textContent=p?.condition||'实验表型未导入';values.replaceChildren();body.replaceChildren();
  metric('readthrough','通读 · WT EGFP',fmt(p?.mean??null),'%',p?.mean!==null&&p?.mean!==undefined?'± '+fmt(p.sd)+' SD · n='+fmt(p.n,0):'无测量值',true);
  metric('background','−ncAA 背景',fmt(p?.background??null),'%',p?.background!==null&&p?.background!==undefined?'± '+fmt(p.background_sd)+' SD · n='+fmt(p.background_n,0):'无测量值');
  metric('net','扣背景通读',fmt(p?.net??null),'pp','+ncAA − (−ncAA)');
  metric('fold','相对 tRNA*',p?.fold===null||p?.fold===undefined?'—':fmt(p.fold),'×',p?.fold===null||p?.fold===undefined?'缺少同条件基线':'同条件扣背景均值比');
  metric('current-energy','当前结构 E',fmt(e.current),'kcal/mol',state.backend||'未选择二级结构');
  metric('mfe','自由折叠 MFE',fmt(e.mfe),'kcal/mol','同序列、同模型');
  metric('energy-gap','ΔE = E − MFE',fmt(e.gap),'kcal/mol',e.temperature===null?'温度未记录':fmt(e.temperature,0)+' °C · 二级结构',true);
  const note=make('p',(p?.normalization||'可通过导入表格的 phenotype_json 列附加实测表型。')+' 扣背景值以百分点 pp 计；均值比为描述量，不表示显著性。');body.append(note);
  if(p){body.append(make('p',p.condition+'；来源：'+p.source));const link=make('a','原文及补充材料');link.href='https://doi.org/'+p.doi;link.target='_blank';link.rel='noopener';body.append(link);}
  body.append(make('p','能量仅针对当前选中的二级配对集合，不是三维模型势能。ΔMFE（当前序列 − 比较参考）='+fmt(e.deltaMfe)+' kcal/mol。不可评估值显示 —。'));
  const ref=state.reference;if(ref)body.append(make('p','结构比较参考：'+ref.id+'；骨架：'+(r.record?.metadata?.scaffold||'未指定')+'。所有位点使用输入携带的明确映射。'));
  const source=r.record?.metadata?.sequence_source;if(source)body.append(make('p','序列：'+source));const interpretation=r.record?.metadata?.interpretation;if(interpretation)body.append(make('p',interpretation));
 }
 const filter=make('select');filter.id='family-filter';filter.setAttribute('aria-label','筛选 tRNA 系列');for(const [value,text]of [['all','全部系列'],['M 系列','M 系列'],['C 系列','C 系列'],['参考骨架','参考骨架']])filter.append(new Option(text,value));document.querySelector('.studio-library>input').after(filter);filter.onchange=()=>globalThis.rnaStudio?.sync();
 function filterList(){const all=state.job?.items||[];for(const node of document.querySelectorAll('.studio-item')){const k=node.querySelector('button')?.dataset.studioKey;if(k==='reference')continue;const meta=all[Number(k)]?.record?.metadata;if(filter.value!=='all'&&meta?.family!==filter.value)node.hidden=true;const p=phenotypeMetrics({sequence:all[Number(k)]?.record?.sequence,record:all[Number(k)]?.record});const small=node.querySelector('button small');if(p&&small&&all[Number(k)]?.status==='completed')small.textContent=p.mean===null?'表型未测':fmt(p.mean)+'% WT EGFP';}const selected=state.job?.id+':'+state.selected;if(selected!==lastSelection){lastSelection=selected;document.querySelector('.studio-item button[aria-selected=true]')?.scrollIntoView({block:'nearest'});}}
 function menu(title,nodes,cls='compact-menu'){const d=make('details',undefined,cls),s=make('summary',title),content=make('div');d.append(s,content);for(const n of nodes)if(n)content.append(n);return d;}
 const controls=document.querySelector('.studio-visual-controls'),toolbar=document.querySelector('.structure-toolbar');
 const display=menu('配色与视图',[$('color-mode'),...document.querySelectorAll('.plot-tools button')]);const inspect=menu('位点与接触',Array.from(document.querySelector('.studio-secondary-tools').children));toolbar.replaceChildren(display,inspect);
 const numberTools=document.querySelector('.studio-numbering-controls');numberTools.classList.add('compact-numbering');controls.prepend(menu('编号与导出',[numberTools,document.querySelector('.studio-export-result')]));
 const actions=document.querySelector('.job-actions');actions.append(menu('更多操作',[$('retry'),$('export'),$('refresh'),$('history-toggle')]));
 const compareExport=make('button','导出构效表');compareExport.type='button';compareExport.id='export-comparison';actions.querySelector('.compact-menu>div').prepend(compareExport);
 compareExport.onclick=async()=>{const job=state.job;if(!job)return;compareExport.disabled=true;try{const results=await Promise.all(job.items.map((r,i)=>r.status==='completed'?adapter.api('api/jobs/'+job.id+'/items/'+i):null));if(state.job?.id!==job.id)throw Error('项目或任务已切换，请从当前任务重新导出');const rows=comparisonRows(results.filter(Boolean),state.reference),url=URL.createObjectURL(new Blob([comparisonTsv(rows)],{type:'text/tab-separated-values;charset=utf-8'})),a=make('a');a.href=url;a.download=(job.project||'test')+'-'+job.id.slice(0,8)+'-structure-function.tsv';document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),60000)}catch(e){notice(e.message)}finally{compareExport.disabled=false}};
 // Keep primary cancel action out of menus while a calculation is active.
 document.addEventListener('click',event=>{for(const m of document.querySelectorAll('.compact-menu[open]'))if(!m.contains(event.target))m.open=false});
 return {render,filterList};
}
