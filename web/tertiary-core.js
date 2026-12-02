export function matureEquivalent(raw){const seq=String(raw||'').replace(/\s/g,'').toUpperCase().replaceAll('T','U');if(!/^[ACGU]+$/.test(seq))return null;return seq.length===69?seq+'CCA':seq.length===72&&seq.endsWith('CCA')?seq:null}
export function modelRenderable(record){return ['completed','candidate'].includes(record?.status)}
export function methodRank(method){return method==='native_zfold_v1'?4:method==='canonical_backbone_v2'?3:method==='canonical_improper_v1'?2:1}
export function queueStatusRequest(job){return {job_id:job.job_id,context_sha256:job.context_sha256,action:'status'}}
export function generationRequest(context,job,record){
 if(job){if(!context)throw Error('缺少当前任务序列');return {path:'api/tertiary/batch',body:{job_id:job.job_id,context_sha256:job.context_sha256,ids:[context.sample_id||context.id]}};}
 return {path:'api/tertiary/generate',body:{id:sampleLabel(record),sequence:record.sequence,...(context?.reference_sequence?{reference_sequence:context.reference_sequence}:{})}};
}
export function methodLabel(method){return method==='native_zfold_v1'?'Zfold原版折叠·质检提示':method==='canonical_backbone_v2'?'参考模板辅助·骨架/旋向约束':method==='canonical_improper_v1'?'糖环手性约束':'原始'}
export function matchSample(record,samples){const seq=matureEquivalent(record?.sequence);if(!seq)return null;return samples.filter(s=>s.sequence===seq).sort((a,b)=>((modelRenderable(b)?20:0)+methodRank(b.structure_method))-((modelRenderable(a)?20:0)+methodRank(a.structure_method)))[0]||null}
export function sequenceComparison(record,reference,known=false){const wt=known?matureEquivalent(reference):null;return {wt,cells:[...record.sequence].map((base,i)=>({index:i+1,base,wt:wt?.[i]??null,mutation:!!wt&&base!==wt[i]}))}}
export function sampleLabel(record){return record?.id==='parent_reference'&&(!record.display_name||record.display_name==='parent_reference')?'parent tRNA':record?.display_name||record?.id||''}
export function annotateRecord(record,context){
 if(!record||!context||matureEquivalent(context.sequence)!==record.sequence)return record;
 const ref=matureEquivalent(context.reference_sequence);
 return {...record,display_name:sampleLabel(context)||sampleLabel(record),library_positions:[],mutation_positions:ref?[...record.sequence].flatMap((b,i)=>b===ref[i]?[]:[i+1]):[]};
}
export function generationAction(record,samples,activeId,method=null){
 const seq=matureEquivalent(record?.sequence),existing=matchSample(record,method?samples.filter(s=>s.structure_method===method):samples);
 if(!seq)return {disabled:true,note:'选择 69 nt 前体或末端含 CCA 的 72 nt 成熟序列'};
 if(existing?.status==='completed')return {disabled:false,note:'已有计算结果，点击打开并查看几何质检'};
 if(existing&&['queued','running','cancelling'].includes(existing.status))return {disabled:false,note:'该结构已在后台队列中；重复提交会复用任务'};
 if(activeId)return {disabled:false,note:'加入后台三维队列，按资源自动连续处理'};
 if(method==='native_zfold_v1')return {disabled:false,note:'采用原版Zfold折叠，无共用模板或额外规范茎区约束；几何异常保留并提示'};
 if(method==='canonical_backbone_v2')return {disabled:false,note:'以已检查的分析参考模板作起点，按序列特异距离约束精修；不是独立从零预测，旧模型保留'};
 if(method==='canonical_improper_v1')return {disabled:false,note:'以显式手性约束生成 72 nt 结构；原始结果保留'};
 return {disabled:false,note:record.sequence.replace(/\s/g,'').length===69?'将末端补 CCA，以 72 nt 成熟序列生成':'使用当前 72 nt 成熟序列生成'};
}
export function resolveSample(context,samples,selected,manual){if(manual&&samples.some(s=>s.id===selected))return selected;return matchSample(context,samples)?.id||''}
export class RequestGate{constructor(){this.generation=0}next(){return ++this.generation}current(token){return token===this.generation}}
export function selectionFor(record,index){const p=record.residue_map?.find(p=>p.sequence_index===index);return p?{auth_asym_id:p.auth_asym_id,auth_seq_id:p.auth_seq_id,...(p.insertion_code?{pdbx_PDB_ins_code:p.insertion_code}:{})}:null}
export function buildMvs(record,url,style='cartoon',highlight=true,coloring='regions'){
 if(!['cartoon','ball_and_stick'].includes(style))throw Error('Unsupported representation');
 if(!['regions','element'].includes(coloring))throw Error('Unsupported coloring');
 const colors=[{kind:'color',params:{color:'#6a9d9b',selector:'all'}}];
 if(coloring==='element')for(const [element,color] of [['C','#909090'],['H','#ffffff'],['N','#3050f8'],['O','#ff0d0d'],['P','#ff8000']])colors.push({kind:'color',params:{color,selector:{type_symbol:element}}});
 if(highlight&&coloring==='regions'){for(const [positions,color] of [[record.mutation_positions,'#e45f8e'],[record.cca_positions,'#06b6c4']]){const selector=(positions||[]).map(i=>selectionFor(record,i)).filter(Boolean);if(selector.length)colors.push({kind:'color',params:{color,selector}})}}
 const bad=[...new Set(record.geometry_quality?.outliers?.map(x=>x.position)||[])].map(i=>selectionFor(record,i)).filter(Boolean);
 if(bad.length&&coloring==='regions')colors.push({kind:'color',params:{color:'#ef8b25',selector:bad}});
 return {metadata:{version:'1.0',timestamp:new Date().toISOString(),title:sampleLabel(record)+' mature72nt'},root:{kind:'root',children:[{kind:'canvas',params:{background_color:'#f5f8f7'}},{kind:'download',params:{url},children:[{kind:'parse',params:{format:'pdb'},children:[{kind:'structure',params:{type:'model',model_index:0},children:[{kind:'component',params:{selector:'all'},children:[{kind:'representation',params:{type:style},children:colors}]}]}]}]}]}};
}
export async function saveLocalFile(path,filename,{fetcher=fetch,doc=document,urlApi=URL,schedule=setTimeout}={}){
 const response=await fetcher(path,{credentials:'same-origin'});
 if(!response.ok){let detail;try{detail=(await response.json()).error}catch{}throw Error(detail||'下载失败 '+response.status)}
 const blob=await response.blob(),url=urlApi.createObjectURL(blob),anchor=doc.createElement('a');
 try{anchor.href=url;anchor.download=filename;doc.body.append(anchor);anchor.click()}
 finally{anchor.remove();schedule(()=>urlApi.revokeObjectURL(url),60000)}
}
