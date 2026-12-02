import {modelForSequence} from '../web/studio-core.js?v=0.10.12-r1';

export function createBackgroundStudio(trna){
 const json=async(path,body)=>{const response=await trna.request(path,body===undefined?{}:{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(body)});const value=await response.json();if(!response.ok)throw Error(value.error||'后台三维请求失败');return value;};
 return async(identity,action,ui={connected:false,state:null})=>{
  const job=await json('/api/jobs/'+identity.job_id),context={job_id:job.id,context_sha256:job.input_sha256};
  if(action.type==='mutationReference'){
   const current=await json('/api/tertiary/mutation-reference',{...context,action:'get'});
   const saved=await json('/api/tertiary/mutation-reference',{...context,action:'set',ids:action.ids,reference:action.reference,expected_version:current.version});
   return {execution:'backend',persisted:true,version:saved.version,mappings:saved.mappings,next:'Call refresh, then reference/overlay and highlight(target:mutations,value:true) to apply in the visible view.'};
  }
  if(action.type==='generate')return {execution:'backend',applied:false,...await json('/api/tertiary/batch',{...context,...(action.ids?{ids:action.ids}:{target:action.target})})};
  if(action.type==='queue')return {execution:'backend',applied:false,...await json('/api/tertiary/queue',{...context,action:action.value})};
  const catalog=await json('/api/tertiary'),queue=await json('/api/tertiary/queue',{...context,action:'status'});
  const references=job.options?.comparison_mode==='position'?await json('/api/tertiary/mutation-reference',{...context,action:'get'}):null;
  const rows=[...(job.reference?[{id:'parent tRNA',record:job.reference,status:job.reference_status}]:[]),...job.items];
  return {execution:'backend',applied:false,ui_connected:ui.connected,state:{...context,project:job.project||'test',
   view:ui.connected?(ui.state?.view??null):null,selected_id:ui.connected?(ui.state?.selected_id??null):null,
   biological_parent:job.reference?{id:job.reference.id,sequence:job.reference.sequence}:null,
   generation_method:catalog.generation_method,
   comparison_references:references,capabilities:['mutationReference','refresh','highlight','reference','overlay'],
   available_models:catalog.records.filter(r=>['completed','candidate'].includes(r.status)).map(r=>({id:r.id,display_name:r.display_name,sequence:r.sequence,status:r.status,structure_method:r.structure_method})),
   items:rows.map(r=>{const model=catalog.generation_method==='canonical_backbone_v2'?queue.items?.find(m=>m.sample_id===r.id):modelForSequence(r.record.sequence,catalog.records);return {id:r.id,sequence:r.record.sequence,status:r.status,model_id:model?.id??null,model_status:model?.status??'not_started',phase:model?.phase??null,template_assisted:model?.template_assisted??false,template:model?.template??null,backbone_quality:model?.backbone_quality??null};}),
   queue:queue.queue,counts:queue.counts},ui_snapshot:ui.state?{stale:!ui.connected,selected_id:ui.state.selected_id??null,view:ui.state.view??null}:null};
 };
}
