import {installQueueView} from './queue-view.js';
import {installFocusLayout} from './focus-layout.js';
import {createStudio} from './studio.js';
import {createPhenotypeView} from './phenotype-view.js';
import {createProjects} from './projects.js';
import * as Viz from './trna-viz.js';
import {makeFrameContext} from './tertiary-compare.js';
import {matureEquivalent} from './tertiary-core.js';
'use strict';
const $=id=>document.getElementById(id),q=selector=>document.querySelectorAll(selector);
const state={mode:'single',job:null,selected:null,result:null,reference:null,backend:null,tab:'structure',poll:null,polling:false,urls:[],lastKey:null,navGeneration:0,selectedNt:1,structureViews:[],comparisonViews:[],inputPreference:null};
const labels={queued:'排队中',running:'分析中',cancelling:'正在取消（当前条目完成后停止）',completed:'已完成',partial:'部分完成',failed:'失败',cancelled:'已取消',interrupted:'服务中断，可恢复',pending:'等待分析'};
const regions={acceptor_stem:'接受臂',d_stem:'D 茎',d_loop:'D 环',anticodon_stem:'反密码子茎',anticodon_loop:'反密码子环',variable_region:'可变区',t_stem:'T 茎',t_loop:'T 环',discriminator:'判别碱基',cca:'CCA',linker:'连接区',unassigned:'未指定'};
const names={bpRNA1m:'structRFM · bpRNA1m',RNAStrAlign:'structRFM · RNAStrAlign',vienna_mfe:'ViennaRNA · MFE'};
function el(tag,text,cls){const node=document.createElement(tag);if(text!==undefined)node.textContent=text;if(cls)node.className=cls;return node}
function show(id,value=true){$(id).hidden=!value}
function notice(text){$('notice').textContent=text;show('notice',!!text)}
function fixed(value,digits=3){return typeof value==='number'&&Number.isFinite(value)?value.toFixed(digits):'—'}
async function api(path,body){
 const response=await fetch(path,{credentials:'same-origin',...(body===undefined?{}:{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(body)})});
 if(!response.ok){let error;try{error=(await response.json()).error}catch{}throw Error(error||'本地服务响应 '+response.status)}
 return response.json();
}
function active(job){return job&&['queued','running','cancelling'].includes(job.status)}
async function health(){
 $('health').textContent='连接本地服务…';$('health').className='badge';
 try{const data=await api('health');$('health').textContent=data.model_files_present===false?'模型文件缺失':'本地服务就绪';$('health').className='badge '+(data.model_files_present===false?'off':'ok')}
 catch(error){$('health').textContent='本地服务未就绪';$('health').className='badge off';notice(error.message)}
}
function setMode(mode){
 setInputs(false,true);state.mode=mode;q('[data-mode]').forEach(b=>b.setAttribute('aria-selected',String(b.dataset.mode===mode)));
 show('reference-fields',mode==='compare');
 $('input-title').textContent=mode==='compare'?'比较参考与突变体':mode==='batch'?'批量提取 tRNA 特征':'输入 tRNA 序列';
 $('sequence-label').textContent=mode==='compare'?'突变体序列／FASTA':mode==='batch'?'FASTA 或含 id、sequence 列的表格':'序列／FASTA';
 $('labels-title').textContent=mode==='compare'?'参考 tRNA 位点标签（可选）':'tRNA 位点标签（可选）';
 $('labels-help').textContent=mode==='compare'?'标签对应参考序列；突变位置通过显式比对映射。存在多种等优插入缺失比对时，不计算逐位点变化。':'每个推理核苷酸对应一个标签，以空格或逗号分隔。未提供时区域记为未指定。CSV 可用 position_labels 列逐条指定。';
}
function options(){return {comparison_mode:state.mode==='compare'&&$('position-comparison').checked?'position':'alignment',device:$('device').value,checkpoints:[$('bprna').checked?'bpRNA1m':null,$('rnastr').checked?'RNAStrAlign':null].filter(Boolean),include_per_nt:$('per-nt').checked,include_similarity:$('similarity').checked,vienna:$('vienna').checked}}
$('analysis-form').addEventListener('submit',async event=>{
 event.preventDefault();notice('');$('submit').disabled=true;
 try{
  const input={cca_mode:$('cca').value};const positionLabels=$('position-labels').value.trim();
  if(positionLabels&&state.mode!=='compare')input.position_labels=positionLabels;
  const body={project:state.project||'test',text:$('sequences').value,format:$('format').value,input_options:input,options:options()};
  if(state.mode==='compare')body.reference={id:$('reference-id').value||'WT',sequence:$('reference').value,cca_mode:$('cca').value,...(positionLabels?{position_labels:positionLabels}:{})};
  const generation=state.navGeneration,job=await api('api/jobs',body);
  if(generation===state.navGeneration&&(state.project||'test')===body.project){state.selected=null;state.lastKey=null;await openJob(job.id)}
  await history();
 }catch(error){notice(error.message)}finally{$('submit').disabled=false}
});
q('[data-mode]').forEach(button=>button.addEventListener('click',()=>setMode(button.dataset.mode)));
$('file').addEventListener('change',async()=>{const file=$('file').files[0];if(!file)return;if(file.size>2000000){notice('文件超过 2 MB，请拆分批次。');return}$('sequences').value=await file.text();$('file-name').textContent=file.name;$('format').value=file.name.toLowerCase().endsWith('.tsv')?'tsv':file.name.toLowerCase().endsWith('.csv')?'csv':'auto'});
$('example').addEventListener('click',()=>{
 const mature='GGGUCGUUAGCUCAGUUGGUAGAGCAGUUGACUUUUAAUCAAUUGGUCGCAGGUUCGAAUCCUGCACGACCCACCA';
 const mutant=mature.slice(0,35)+(mature[35]==='A'?'U':'A')+mature.slice(36);
 $('cca').value='mature';$('format').value='fasta';$('sequences').value=state.mode==='compare'?'>example_mutant\n'+mutant:state.mode==='batch'?'>example_reference\n'+mature+'\n>example_mutant\n'+mutant:'>example_tRNA\n'+mature;
 $('reference').value=mature;$('reference-id').value='example_reference';$('position-labels').value='';notice('已载入演示序列；未附标准位点映射，变化位置按序列坐标显示。');
});
async function history(){
 try{
  const data=await api('api/jobs');const jobs=data.jobs.filter(j=>(j.project||'test')===(state.project||'test'));$('history-count').textContent=String(jobs.length);$('history-list').replaceChildren();
  for(const job of jobs){const button=el('button',undefined,'history-row');button.append(el('strong',state.project||'test'),el('span',labels[job.status]||job.status),el('span',job.completed+' / '+job.total),el('span',new Date(job.created_at*1000).toLocaleString('zh-CN')));button.addEventListener('click',()=>{openJob(job.id).catch(e=>notice(e.message));show('history',false);$('history-toggle').setAttribute('aria-expanded','false')});$('history-list').append(button)}
  await globalThis.rnaProjects?.refresh();
  if(!data.jobs.length)$('history-list').append(el('p','还没有本地任务。','hint'));
 }catch(error){notice(error.message)}
}
$('history-toggle').addEventListener('click',()=>{const open=$('history').hidden;show('history',open);$('history-toggle').setAttribute('aria-expanded',String(open));if(open)history()});
async function openJob(id){
 const generation=++state.navGeneration;clearTimeout(state.poll);
 const job=await api('api/jobs/'+id);if(generation!==state.navGeneration)return;if(state.job?.id!==id){state.lastKey=null;state.selected=null;state.reference=null}
 state.job=job;try{localStorage.setItem('structrfm-last-job',id)}catch{}
 globalThis.rnaProjects?.setCurrent(job.project||'test');
 show('empty',false);show('job-panel');renderJob();
 if(job.reference_status==='completed'&&!state.reference){const reference=await api('api/jobs/'+id+'/reference');if(generation!==state.navGeneration)return;state.reference=reference}
 const first=job.items.findIndex(i=>i.status==='completed');
 if(state.selected===null&&first>=0)state.selected=first;
 if(state.selected==='reference'&&state.reference)await selectItem('reference');
 else if(state.selected!==null&&job.items[state.selected]?.status==='completed')await selectItem(state.selected);
 else{show('result',false);show('pending');$('pending').textContent=active(job)?'模型按需加载与分析中。首条结果完成后会自动显示。':'选择一个已完成条目查看结果。'}
 if(generation!==state.navGeneration)return;
 if(active(job))schedulePoll();else{clearTimeout(state.poll);history()}
}
function schedulePoll(){clearTimeout(state.poll);state.poll=setTimeout(async()=>{if(state.polling)return schedulePoll();state.polling=true;try{if(state.job)await openJob(state.job.id)}catch(error){notice(error.message);schedulePoll()}finally{state.polling=false}},2000)}
function renderJob(){
 const job=state.job,done=job.items.filter(i=>i.status==='completed').length,failed=job.items.filter(i=>i.status==='failed').length;
 $('job-title').textContent=job.items.length>1?'structRFM-tRNA · '+(state.reference?'参考 + ':'')+job.items.length+' 条序列':'structRFM-tRNA · '+job.items[0].id;$('job-title').title='任务 '+job.id.slice(0,8);$('job-status').textContent=(labels[job.status]||job.status)+' · '+done+' / '+job.items.length+' 条完成'+(state.reference?' · 参考已完成':'')+(failed?' · '+failed+' 条失败':'');
 $('progress').max=job.items.length;$('progress').value=done+failed;$('cancel').hidden=!active(job);$('retry').hidden=active(job)||job.status==='completed';$('export').disabled=!done;
 const errors=[job.error,...job.items.filter(i=>i.error).map(i=>i.id+'：'+i.error)].filter(Boolean);$('job-error').textContent=errors.join('\n');show('job-error',errors.length>0);
 $('items').replaceChildren();
 if(state.reference){const parent=el('button',undefined,'reference-item');parent.setAttribute('role','option');parent.setAttribute('aria-selected',String(state.selected==='reference'));parent.title=state.reference.id;parent.dataset.studioKey="reference";parent.append(el('span',state.reference.id),el('small','比较参考 · '+state.reference.length_nt+' nt'));parent.addEventListener('click',()=>{state.selected='reference';selectItem('reference').catch(e=>notice(e.message));renderJob()});$('items').append(parent)}
 job.items.forEach((item,index)=>{const button=el('button');button.dataset.studioKey=String(index);button.setAttribute('role','option');button.setAttribute('aria-selected',String(index===state.selected));button.append(el('span',item.id),el('small',labels[item.status]||item.status));button.addEventListener('click',()=>{state.selected=index;if(item.status==='completed')selectItem(index).catch(e=>notice(e.message));else{show('result',false);show('pending');$('pending').textContent=item.error||labels[item.status]||item.status}renderJob()});$('items').append(button)});globalThis.rnaStudio?.sync();
}
async function selectItem(index){
 const key=state.job.id+':'+index;
 if(state.lastKey===key&&state.result){show('pending',false);show('result');renderComparison();return}
 const result=index==='reference'?(state.reference||await api('api/jobs/'+state.job.id+'/reference')):await api('api/jobs/'+state.job.id+'/items/'+index);
 if(state.job.id+':'+state.selected!==key)return;
 state.lastKey=key;state.result=result;state.backend=Object.keys(result.structures)[0]||null;state.selectedNt=result.reference_comparison?.mutations?.find(m=>m.variant_index)?.variant_index||1;
 state.urls.forEach(url=>URL.revokeObjectURL(url));state.urls=[];
 show('pending',false);show('result');renderResult();renderJob();
}
function metric(title,value,unit=''){const node=el('div',undefined,'metric');node.append(el('span',title));const strong=el('strong',value);strong.append(el('small',unit));node.append(strong);return node}
function image(svg,alt){const img=el('img');img.alt=alt;const url=URL.createObjectURL(new Blob([svg],{type:'image/svg+xml'}));state.urls.push(url);img.src=url;return img}
function table(headers,rows){const wrap=el('div',undefined,'table-scroll'),table=el('table'),thead=el('thead'),head=el('tr');headers.forEach(t=>head.append(el('th',t)));thead.append(head);table.append(thead);const body=el('tbody');rows.forEach(row=>{const tr=el('tr');row.forEach(value=>tr.append(el('td',value??'—')));body.append(tr)});table.append(body);wrap.append(table);return wrap}
function clearViews(kind){for(const view of state[kind]||[])view.destroy?.();state[kind]=[]}
function legend(container,items){container.replaceChildren(...items.map(([text,color])=>{const span=el('span'),dot=el('i');dot.style.background=color;span.append(dot,document.createTextNode(text));return span}))}
function setInputs(collapsed,manual=false){const app=document.querySelector('.app');app.dataset.inputs=collapsed?'closed':'open';$('toggle-input').textContent=collapsed?'编辑输入':'收起输入';$('toggle-input').setAttribute('aria-expanded',String(!collapsed));if(manual)state.inputPreference=collapsed}
function autoInputs(){if(state.result&&state.inputPreference===null)setInputs(true)}
$('toggle-input').addEventListener('click',()=>setInputs(document.querySelector('.app').dataset.inputs!=='closed',true));
window.addEventListener('resize',autoInputs);
function renderOverview(){
 const r=state.result,s=r.structures[state.backend],c=r.reference_comparison,summary=Viz.pairAgreement(r.structures);$('metrics').replaceChildren();
 const composition=el('div',undefined,'overview-card composition-card'),donut=el('div');const counts=Viz.compositionView(donut,r.sequence),info=el('div');info.append(el('span','序列组成','overview-label'));const bases=el('div',undefined,'base-counts');for(const base of 'ACGU'){const span=el('span',base+' '+counts[base]);span.style.setProperty('--base-color',Viz.BASE_COLORS[base]);bases.append(span)}info.append(bases);composition.append(donut,info);$('metrics').append(composition);
 const folding=el('div',undefined,'overview-card');folding.append(el('span','当前预测的配对分布','overview-label'),el('strong',s?Math.round(s.paired_fraction*100)+'% 核苷酸参与配对':'未请求结构'));const bar=el('div',undefined,'visual-meter'),fill=el('i');fill.style.width=(s?s.paired_fraction*100:0)+'%';bar.append(fill);folding.append(bar,el('small',s?s.pair_count+' 对配对 · '+(r.length_nt-2*s.pair_count)+' 个未配对核苷酸':'可在分析设置中选择二级结构权重'));$('metrics').append(folding);
 const agreement=el('div',undefined,'overview-card');agreement.append(el('span','方法间配对一致性','overview-label'),el('strong',summary.methods<2?'单一方法':summary.fraction===null?'均未预测到配对':Math.round(summary.fraction*100)+'% 共同配对'));const agreementBar=el('div',undefined,'visual-meter agreement'),agreementFill=el('i');agreementFill.style.width=(summary.methods>1&&summary.fraction!==null?summary.fraction*100:0)+'%';agreementBar.append(agreementFill);agreement.append(agreementBar,el('small',summary.methods+' 种方法 · 共同配对 / 配对并集，非准确率或置信度'));$('metrics').append(agreement);
}
function renderResult(){
 const r=state.result;document.querySelector('.app').dataset.hasResults='true';$('backend').replaceChildren(...Object.keys(r.structures).map(name=>{const option=el('option',names[name]||name);option.value=name;return option}));$('backend').value=state.backend||'';
 renderStructure();renderComparison();renderFeatures();$('provenance').textContent=JSON.stringify({record:r.record,device:r.device,elapsed_seconds:r.elapsed_seconds,peak_gpu_memory_mib:r.peak_gpu_memory_mib,provenance:r.provenance,thermodynamics:r.thermodynamics},null,2);setTab(state.tab);autoInputs();
}
function renderRibbon(result){
 $('sequence-ribbon').replaceChildren();const mutations=new Set((result.reference_comparison?.mutations||[]).map(m=>m.variant_index).filter(Boolean));
 [...result.sequence].forEach((base,i)=>{const button=el('button',base,'base-tile'+(mutations.has(i+1)?' mutated':''));button.style.setProperty('--base-color',Viz.BASE_COLORS[base]);button.dataset.index=String(i+1);button.append(el('small',result.record.position_map[i]?.position_label?(result.record.position_map[i].position_label+(result.record.position_map[i].numbering_uncertain?'?':'')):i+1));button.title='序列 '+(i+1)+(result.record.position_map[i].position_label?' / tRNA '+result.record.position_map[i].position_label:'');button.setAttribute('aria-label',button.title+' '+base);button.addEventListener('click',()=>selectPosition(i+1));$('sequence-ribbon').append(button)});
}
function renderStructure(){globalThis.rnaStudio?.decorate(state.reference);globalThis.rnaStudio?.decorate(state.result);
 clearViews('structureViews');const r=state.result,s=r.structures[state.backend];$('plot').replaceChildren();$('contact-map').replaceChildren();$('impact-profile').replaceChildren();$('sequence-view').replaceChildren();$('structure-metrics').replaceChildren();renderOverview();renderRibbon(r);$('zoom').disabled=!s;
 if(!s){$('structure-insight').textContent='本次仅提取模型表征';$('plot').append(el('p','未请求二级结构；可在分析设置中选择预测权重。','hint'));show('impact-section',!!r.reference_comparison);if(r.reference_comparison)state.structureViews.push(Viz.impactView($('impact-profile'),{result:r,onSelect:selectPosition}));selectPosition(state.selectedNt);return}
 const comparison=r.reference_comparison,ref=state.reference?.structures[state.backend],changes=Viz.classifyPairs(s.pairs,ref?.pairs,comparison?.variant_to_reference??null,comparison?.alignment_ambiguous||false);
 const gained=changes.current.filter(p=>p.kind==='gained').length,lost=changes.lost.length+changes.unmappedLost.length;
 $('structure-insight').textContent=comparison?.alignment_ambiguous?'比对有歧义，结构差异暂不作逐位点解释':changes.comparable?(gained||lost?'配对重排 · '+lost+' 对丢失，'+gained+' 对新增':'当前二级结构预测中，配对模式保持'):'从结构出发，定位每个核苷酸';
 const view=Viz.structureView($('plot'),{result:r,backend:state.backend,reference:state.reference,colorMode:$('color-mode').value,anticodonPositions:globalThis.rnaStudio?.positions(r)||[],onSelect:selectPosition});state.structureViews.push(view);
 state.structureViews.push(Viz.contactView($('contact-map'),{result:r,backend:state.backend,reference:state.reference,onSelect:selectPosition}));
 legend($('base-legend'),$('color-mode').value==='region'?[...new Set(r.record.position_map.map(p=>p.region))].map(region=>[regions[region]||region,Viz.REGION_COLORS[region]]):$('color-mode').value==='impact'?[['较小表征变化','#d1eee8'],['较大表征变化','#c89b58'],['突变位置','#d64e85']]:[...('ACGU')].map(base=>[base,Viz.BASE_COLORS[base]]));
 legend($('pair-legend'),changes.comparable?[['保持','#8198a2'],['新增','#109e91'],['丢失','#d75a86']]:[['预测配对','#8198a2']]);
 show('impact-section',!!comparison);if(comparison)state.structureViews.push(Viz.impactView($('impact-profile'),{result:r,onSelect:selectPosition}));
 const mapped=r.record.position_map.some(p=>p.position_label!==null);$('structure-note').textContent=(names[state.backend]||s.source)+'；'+(mapped?'区域按明确的 tRNA 位点映射。':'未提供标准位点映射，区域保持未指定。')+(r.record.cca_added_display?' 图中附加 CCA 仅用于展示，不参与本次折叠或表征。':'')+(changes.unmappedLost.length?' 有 '+changes.unmappedLost.length+' 对参考配对涉及已缺失的碱基，见参考图。':'');
 const mutationIndices=new Set((comparison?.mutations||[]).map(m=>m.variant_index).filter(Boolean));$('sequence-view').append(document.createTextNode('Seq: '));[...s.display_sequence].forEach((base,index)=>{const span=el('span',base);span.dataset.index=String(index+1);if(index>=r.length_nt)span.className='cca';else if(mutationIndices.has(index+1))span.className='mutation';span.addEventListener('click',()=>{if(index<r.length_nt)selectPosition(index+1)});$('sequence-view').append(span)});$('sequence-view').append(document.createTextNode('\nStr: '+s.display_dot_bracket));
 for(const [label,value] of [['配对数',s.pair_count],['G:U 配对',s.gu_pair_count],['其他配对',s.other_pair_count],['MFE（kcal/mol）',fixed(r.thermodynamics?.mfe_kcal_mol,2)]])$('structure-metrics').append(el('span',label+' '+value));
 const profile=Viz.impactProfile(r),rows=profile.map(p=>[p.index,p.label,p.base,regions[p.region]||p.region,p.delta===null?'—':fixed(p.delta)]);const node=table(['序列坐标','tRNA 位点','碱基','区域','Δ 表征 L2'],rows);node.querySelectorAll('tbody tr').forEach((tr,i)=>{tr.dataset.index=String(i+1);tr.addEventListener('click',()=>selectPosition(i+1))});$('position-table').replaceChildren(node);selectPosition(state.selectedNt);globalThis.rnaStudio?.updateOverview();globalThis.rnaStudio?.sync();
}
function selectPosition(index,partner,fromTertiary=false){
 const r=state.result;if(!r||!Number.isInteger(index)||index<1||index>r.length_nt)return;state.selectedNt=index;
 const s=r.structures[state.backend],pair=s?.pairs.find(p=>p.includes(index));partner=partner??pair?.find(i=>i!==index);
 q('#sequence-view span,#sequence-ribbon button').forEach(span=>{span.classList.toggle('selected',Number(span.dataset.index)===index);span.classList.toggle('partner',Number(span.dataset.index)===partner)});q('#position-table tr').forEach(tr=>tr.classList.toggle('selected',Number(tr.dataset.index)===index));
 for(const view of [...state.structureViews||[],...state.comparisonViews||[]])view.select?.(index,partner);state.dialogView?.select?.(index,partner);
 const p=r.record.position_map[index-1],mutation=r.reference_comparison?.mutations.find(m=>m.variant_index===index),value=Viz.impactProfile(r)[index-1].delta,detail=$('nt-detail');detail.replaceChildren(el('span','当前选中','overview-label'),el('strong',(p.position_label?'Sprinzl '+p.position_label:'序列第 '+index+' 位')+' · '+r.sequence[index-1]+(p.position_label?' · 输入 '+index:''))); 
 if(p.numbering_uncertain)detail.append(el('small','此位点 Sprinzl 编号需核对'));if(mutation){const tag=el('span',(mutation.reference_base||'−')+' → '+(mutation.variant_base||'−'),'mutation-badge');detail.append(tag)}detail.append(el('p',p.region==='unassigned'?'未指定标准 tRNA 区域':regions[p.region]),el('p',partner?'与序列第 '+partner+' 位 '+r.sequence[partner-1]+' 配对':'当前结构中未配对'));if(value!==null)detail.append(el('small','相对参考表征变化 ΔL2 '+fixed(value)));
 globalThis.rnaStudio?.sync();
 if(!fromTertiary)for(const id of ['tertiary-frame','tertiary-expanded-frame']){const frame=$(id);if(frame.getAttribute('src')&&frame.getAttribute('src')!=='about:blank')frame.contentWindow?.postMessage({type:'rna-tertiary-position',job_id:state.job.id,context_sha256:state.job.input_sha256,sequence:r.sequence,index},location.origin)}
}
function renderComparison(){
 clearViews('comparisonViews');const node=$('comparison-tab'),r=state.result,c=r.reference_comparison;node.replaceChildren();if(!c){node.append(el('div','使用“突变体比较”模式添加参考，即可对照结构、配对变化和沿序列的模型响应。','empty-comparison'));return}
 node.append(el('h3','参考与突变体 · '+c.reference_id));
 if(c.alignment_ambiguous)node.append(el('p','存在多种等优插入缺失比对。下方分别展示结构；不映射丢失配对或逐位点表征差异。','error'));
 if(state.reference){const plots=el('div',undefined,'comparison-plots');for(const [title,data,isVariant] of [['参考',state.reference,false],['突变体',r,true]]){if(!data.structures[state.backend])continue;const box=el('div',undefined,'visual-card');box.append(el('h3',title+' · '+data.id));const plot=el('div',undefined,'comparison-plot');box.append(plot);plots.append(box);const view=Viz.structureView(plot,{result:data,backend:state.backend,reference:isVariant?state.reference:null,compact:true,onSelect:isVariant?selectPosition:(index)=>{const mapping=c.variant_to_reference||{};const mapped=c.alignment_ambiguous?null:Object.entries(mapping).find(([,i])=>i===index)?.[0];if(mapped)selectPosition(Number(mapped))}});state.comparisonViews.push(isVariant?view:{select(index){const mapped=c.alignment_ambiguous?null:c.variant_to_reference?.[index];view.select(mapped??-1)},destroy(){view.destroy?.()}})}node.append(plots)}
 const paired=el('div',undefined,'visual-card');paired.append(el('h3','不同方法看到的配对变化'));const rows=el('div',undefined,'difference-bars');const changes=Object.entries(c.structure_differences),max=Math.max(1,...changes.map(([,v])=>v.base_pair_distance));for(const [backend,change] of changes){const row=el('div',undefined,'difference-row'),name=el('span',names[backend]||backend),bar=el('div',undefined,'difference-bar');const lost=el('i',undefined,'lost'),gained=el('i',undefined,'gained');lost.style.width=change.pairs_lost_reference_coordinates.length/max*100+'%';gained.style.width=change.pairs_gained_variant_coordinates.length/max*100+'%';bar.append(lost,gained);bar.title='丢失 '+change.pairs_lost_reference_coordinates.length+' 对；新增 '+change.pairs_gained_variant_coordinates.length+' 对';row.append(name,bar,el('small',change.base_pair_distance===0?'配对保持':change.base_pair_distance+' 对变化'));rows.append(row)}if(!changes.length)rows.append(el('p','当前没有可作明确坐标比较的配对结果。','hint'));paired.append(rows);const key=el('div',undefined,'chart-legend');legend(key,[['丢失','#d75a86'],['新增','#109e91']]);paired.append(key);node.append(paired);
 const profile=el('div',undefined,'visual-card');profile.append(el('h3','表征变化与突变位置'));const profilePlot=el('div');profile.append(profilePlot);node.append(profile);state.comparisonViews.push(Viz.impactView(profilePlot,{result:r,onSelect:selectPosition}));
 const raw=el('details',undefined,'raw-data');raw.append(el('summary','查看精确突变、比对和表征差异'),el('pre','Ref: '+c.aligned_reference+'\nVar: '+c.aligned_variant,'alignment'),table(['类型','参考坐标','突变体坐标','参考位点','原碱基','新碱基'],c.mutations.map(m=>[{substitution:'替换',insertion:'插入',deletion:'缺失'}[m.type],m.reference_index,m.variant_index,m.position_label,m.reference_base,m.variant_base])),el('p','CLS ΔL2 '+fixed(c.embedding_difference.cls_l2)+' · 余弦相似性 '+fixed(c.embedding_difference.cls_cosine_similarity,5),'hint'));node.append(raw);if(state.selectedNt)selectPosition(state.selectedNt);
}
function renderFeatures(){
 const node=$('features-tab'),r=state.result;node.replaceChildren();
 for(const [title,description] of [['整条序列表征','CLS：768 维；核苷酸平均表征：768 维。完整数值保存在 CSV / Parquet / NPZ。'],['逐核苷酸与区域表征',r.length_nt+' × 768；'+(state.job.options.include_per_nt?'逐核苷酸表征已保存。':'本次未保存逐核苷酸数组。')+(r.region_embedding_names.length?' 区域汇总：'+r.region_embedding_names.map(n=>regions[n]||n).join('、')+'。':' 未提供位点映射，未生成解剖区域表征。')],['供后续机器学习复用','“导出特征包”包含可解释指标、模型表征、位置映射、结构与运行溯源。降维、筛选和训练需在训练数据内完成。']]){const card=el('div',undefined,'feature-card');card.append(el('h3',title),el('p',description));node.append(card)}
 if(r.similarity_preview){const p=r.similarity_preview;node.append(el('h3','核苷酸特征相似性矩阵'));node.append(el('p','矩阵为特征内积，不代表碱基配对概率。色阶范围 '+fixed(p.min)+' → '+fixed(p.max)+'。','hint'));const canvas=el('canvas');canvas.width=p.size;canvas.height=p.size;canvas.style.width='min(100%,360px)';canvas.setAttribute('aria-label','特征内积相似性热图');const ctx=canvas.getContext('2d'),pixels=ctx.createImageData(p.size,p.size);p.values.forEach((v,i)=>{pixels.data[i*4]=245-v*.85;pixels.data[i*4+1]=249-v*.45;pixels.data[i*4+2]=246-v*.5;pixels.data[i*4+3]=255});ctx.putImageData(pixels,0,0);node.append(canvas)}
}
function setTab(tab){state.tab=tab;q('[data-tab]').forEach(button=>button.setAttribute('aria-selected',String(button.dataset.tab===tab)));for(const key of ['structure','tertiary','comparison','features','provenance'])show(key+'-tab',tab===key);if(tab==='tertiary')openTertiary();globalThis.rnaStudio?.sync()}
q('[data-tab]').forEach(button=>button.addEventListener('click',()=>setTab(button.dataset.tab)));
$('backend').addEventListener('change',()=>{state.backend=$('backend').value;renderStructure();renderComparison()});
$('color-mode').addEventListener('change',renderStructure);
$('zoom-in').addEventListener('click',()=>state.structureViews[0]?.zoom?.(1.25));
$('zoom-out').addEventListener('click',()=>state.structureViews[0]?.zoom?.(.8));
$('reset-view').addEventListener('click',()=>state.structureViews[0]?.reset?.());
$('cancel').addEventListener('click',async()=>{const id=state.job.id;try{await api('api/jobs/'+id+'/cancel',{});if(state.job?.id===id)await openJob(id)}catch(e){notice(e.message)}});
$('retry').addEventListener('click',async()=>{const id=state.job.id;try{state.lastKey=null;await api('api/jobs/'+id+'/retry',{});if(state.job?.id===id)await openJob(id)}catch(e){notice(e.message)}});
async function exportFeatures(){
 const id=state.job.id,button=$('export');button.disabled=true;button.textContent='正在打包…';
 try{const response=await fetch('api/jobs/'+id+'/export',{credentials:'same-origin'});if(!response.ok)throw Error((await response.json()).error||'导出失败');const url=URL.createObjectURL(await response.blob()),a=el('a');a.href=url;a.download='structrfm-'+id.slice(0,8)+'.zip';document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),60000)}catch(error){notice(error.message);throw error}finally{button.textContent='导出特征包';button.disabled=false}
}
$('export').addEventListener('click',()=>exportFeatures().catch(()=>{}));
$('zoom').addEventListener('click',()=>{if(!state.result?.structures[state.backend])return;$('dialog-title').textContent=state.result.id+' · '+(names[state.backend]||state.backend);$('plot-dialog').showModal();state.dialogView?.destroy?.();state.dialogView=Viz.structureView($('dialog-plot'),{result:state.result,backend:state.backend,reference:state.reference,colorMode:$('color-mode').value,anticodonPositions:globalThis.rnaStudio?.positions(state.result)||[],onSelect:selectPosition});selectPosition(state.selectedNt)});
$('close-dialog').addEventListener('click',()=>$('plot-dialog').close());
$('plot-dialog').addEventListener('close',()=>{state.dialogView?.destroy?.();state.dialogView=null});
$('refresh').addEventListener('click',async()=>{notice('');await health();await history();if(state.job)await openJob(state.job.id)});
window.addEventListener('message',event=>{if(event.source!==window.parent||event.origin!==location.origin)return;const data=event.data;if(data?.channel!=='dsh-structrfm-trna'||data.type!=='theme'||!data.tokens)return;document.documentElement.style.colorScheme=data.dark?'dark':'light';for(const [key,value] of Object.entries(data.tokens))if(/^--wb-[a-z-]+$/.test(key)&&typeof value==='string')document.documentElement.style.setProperty(key,value)});
window.addEventListener('beforeunload',()=>{clearTimeout(state.poll);state.urls.forEach(url=>URL.revokeObjectURL(url))});
(async()=>{const generation=state.navGeneration;await health();await history();try{if(generation===state.navGeneration)await globalThis.rnaProjects?.restore()}catch(error){notice(error.message)}})();


let expandedState=null;
function sendTertiaryContext(frame=$('tertiary-frame')){if(state.result)frame.contentWindow?.postMessage({...makeFrameContext(state.job,state.result,state.reference,state.selected==='reference'?'parent tRNA':state.result.id),numbering:globalThis.rnaStudio?.numberingPayload(),position:state.selectedNt,...(frame===$('tertiary-expanded-frame')&&expandedState?{view_state:expandedState}:{})},location.origin)}
function openTertiary(){const frame=$('tertiary-frame');if(!frame.getAttribute('src'))frame.src='tertiary.html?embedded=1';else sendTertiaryContext()}
$('tertiary-frame').addEventListener('load',()=>sendTertiaryContext());
async function receiveTertiaryPosition(data){
 const job=state.job,generation=state.navGeneration;if(!job||data.job_id!==job.id||data.context_sha256!==job.input_sha256||!Number.isInteger(data.index)||data.index<1)return;
 const sequence=matureEquivalent(data.sequence);if(!sequence)return;let selected;
 if(matureEquivalent(state.reference?.sequence)===sequence)selected='reference';else selected=job.items.findIndex(item=>item.status==='completed'&&matureEquivalent(item.record?.sequence)===sequence);
 if(selected===undefined||selected===-1)return;
 if(state.selected!==selected){state.selected=selected;await selectItem(selected);renderJob()}
 if(state.job?.id===job.id&&state.navGeneration===generation&&matureEquivalent(state.result?.sequence)===sequence&&data.index<=state.result.length_nt)selectPosition(data.index);
}
window.addEventListener('message',event=>{const main=$('tertiary-frame'),expanded=$('tertiary-expanded-frame'),data=event.data;if(event.origin!==location.origin||![main.contentWindow,expanded.contentWindow].includes(event.source))return;
 if(data?.type==='rna-tertiary-expand'&&event.source===main.contentWindow){expandedState=data.state;expanded.src='tertiary.html?expanded=1';$('tertiary-dialog').showModal()}
 if(data?.type==='rna-tertiary-state'&&event.source===expanded.contentWindow&&data.job_id===state.job?.id&&data.context_sha256===state.job?.input_sha256)expandedState=data.state;
 if(data?.type==='rna-tertiary-position')receiveTertiaryPosition(data).catch(e=>notice(e.message));
});
$('close-tertiary').addEventListener('click',()=>$('tertiary-dialog').close());
$('tertiary-dialog').addEventListener('close',()=>{if(expandedState)$('tertiary-frame').contentWindow?.postMessage({type:'rna-tertiary-restore',job_id:state.job?.id,context_sha256:state.job?.input_sha256,state:expandedState},location.origin);expandedState=null;$('tertiary-expanded-frame').src='about:blank'});

$('tertiary-expanded-frame').addEventListener('load',()=>sendTertiaryContext($('tertiary-expanded-frame')));

globalThis.rnaStudio=createStudio({state,api,notice,setTab,selectItem,selectPosition,renderJob,renderStructure,sendContext:sendTertiaryContext,exportFeatures});
function clearProjectJob(){clearTimeout(state.poll);state.job=null;state.selected=null;state.reference=null;state.result=null;state.lastKey=null;state.inputPreference=null;show('job-panel',false);show('empty');document.querySelector('.app').dataset.hasResults='false';globalThis.rnaPhenotypes?.render();globalThis.rnaFocus?.sync()}
globalThis.rnaProjects=createProjects({state,api,notice,openJob,clearJob:clearProjectJob,showInput:()=>setInputs(false)});
globalThis.rnaPhenotypes=createPhenotypeView({state,notice,setMode,api});

globalThis.rnaFocus=installFocusLayout({state});

globalThis.rnaQueue=installQueueView({state,api,notice});
