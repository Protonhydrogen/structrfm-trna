import {sampleLabel,selectionFor,modelRenderable} from './tertiary-core.js';
export const ROLE_COLORS={mutation:'#d94f91',anticodon:'#dfaa32',geometry:'#ef8b25'};
export function withNumberedAnticodon(alignment,records,numbering){
 if(!numbering?.by_sequence)return alignment;const models={...alignment.models};
 for(const record of records){const a=models[record.id],labels=numbering.by_sequence[record.sequence];if(!a||a.anticodon_status==='confirmed'||!Array.isArray(labels)||labels.length!==record.sequence.length)continue;const positions=['34','35','36'].map(x=>labels.indexOf(x)+1);if(positions[0]>0&&positions[1]===positions[0]+1&&positions[2]===positions[1]+1)models[record.id]={...a,anticodon_positions:positions,anticodon_status:numbering.status};}
 return {...alignment,models};
}
export function makeFrameContext(job,result,reference,sampleId=result.id){return {type:'rna-tertiary-context',record:{id:result.id,sample_id:sampleId,sequence:result.sequence,reference_sequence:reference?.sequence},job:job?{job_id:job.id,context_sha256:job.input_sha256,parent_sha256:job.reference?.sequence_sha256}:null}}
export function firstAtomicLocation(loci){
 const e=loci?.kind==='element-loci'?loci.elements?.[0]:null;if(!e||e.unit.kind!==0)return null;
 const local=typeof e.indices==='number'?new Int32Array(new Float64Array([e.indices]).buffer)[0]:e.indices[0];
 const atom=e.unit.elements[local],model=e.unit.model,h=model.atomicHierarchy;if(!Number.isInteger(atom)||!h)return null;
 const residue=h.residueAtomSegments.index[atom],chain=h.chainAtomSegments.index[atom];
 return {model_id:model.id,auth_asym_id:h.chains.auth_asym_id.value(chain),auth_seq_id:h.residues.auth_seq_id.value(residue),insertion_code:h.residues.pdbx_PDB_ins_code?.value(residue)||''};
}
export function modelColor(id,ids=[id]){const palette=['#3267c8','#19836d','#7b4bbb','#d26b24','#cc4772','#6d7827','#3a8a9f','#80634a'],used=new Set();for(const key of [...new Set([...ids,id].filter(Boolean))].sort()){let n=0;for(const c of key)n=(n*31+c.charCodeAt(0))>>>0;let index=n%8;for(let i=0;i<8&&used.has(index);i++)index=(index+1)%8;used.add(index);if(key===id)return palette[index]}}
export function changeSelection(state,action,records){
 const available=new Set(records.filter(r=>r.status===undefined||modelRenderable(r)).map(r=>r.id));
 const next={...state,visible:state.visible.filter(id=>available.has(id))};
 if(!available.has(action.id))throw Error('该样本尚无可用三维结构');
 if(action.type==='toggle')next.visible=next.visible.includes(action.id)?next.visible.filter(id=>id!==action.id):[...next.visible,action.id];
 else if(action.type==='reference')next.reference=action.id;
 else if(action.type==='active'){next.active=action.id;if(!next.visible.includes(action.id))next.visible.push(action.id)}
 else throw Error('Unknown selection action');
 if(new Set([...next.visible,next.reference]).size>8)throw Error('最多同时比较8份模型（含隐藏参考）');
 if(!next.visible.includes(next.active))next.active=next.visible[0]||null;
 return next;
}
export function toMvsMatrix(matrix){
 if(!Array.isArray(matrix)||matrix.length!==16||!matrix.every(Number.isFinite))throw Error('Invalid transform matrix');
 const r=[matrix.slice(0,3),matrix.slice(4,7),matrix.slice(8,11)];
 const det=r[0][0]*(r[1][1]*r[2][2]-r[1][2]*r[2][1])-r[0][1]*(r[1][0]*r[2][2]-r[1][2]*r[2][0])+r[0][2]*(r[1][0]*r[2][1]-r[1][1]*r[2][0]);
 if(Math.abs(det-1)>1e-5||r.some((a,i)=>r.some((b,j)=>Math.abs(a.reduce((s,v,k)=>s+v*b[k],0)-(i===j?1:0))>1e-5))||matrix.slice(12).some((v,i)=>Math.abs(v-(i===3?1:0))>1e-8))throw Error('Invalid proper rotation');
 return Array.from({length:16},(_,i)=>matrix[(i%4)*4+Math.floor(i/4)]);
}
export function buildComparisonMvs(records,alignment,urlFor,options={}){
 const {visible=records.map(r=>r.id),active=null,reference=null,style='cartoon',coloring='regions',mutations=true,anticodon=true,cca=false,display={}}=options;
 if(!['cartoon','ball_and_stick'].includes(style)||!['regions','element'].includes(coloring))throw Error('Unsupported representation');
 const children=[{kind:'canvas',params:{background_color:'#f5f8f7'}}];
 for(const id of visible){
  const record=records.find(r=>r.id===id),a=alignment.models[id];
  if(!record||!a||record.pdb_sha256!==a.pdb_sha256)throw Error('Model changed / 三维模型已变化');
  const mutation=a.mutation_positions||[],anti=a.anticodon_positions||[],selector=positions=>positions.map(i=>selectionFor(record,i)).filter(Boolean);
  const colors=[{kind:'color',params:{color:modelColor(id,[...visible,reference]),selector:'all'}}];
  if(coloring==='element'&&style==='ball_and_stick')for(const [element,color]of [['C','#909090'],['H','#ffffff'],['N','#3050f8'],['O','#ff0d0d'],['P','#ff8000']])colors.push({kind:'color',params:{color,selector:{type_symbol:element}}});
  else{
   if(cca&&record.cca_positions?.length)colors.push({kind:'color',params:{color:'#06b6c4',selector:selector(record.cca_positions)}});
   if(anticodon&&anti.length)colors.push({kind:'color',params:{color:ROLE_COLORS.anticodon,selector:selector(anti)}});
   const bad=[...new Set([...(record.quality_positions||[]),...(record.geometry_quality?.outliers?.map(x=>x.position)||[])])];if(bad.length)colors.push({kind:'color',params:{color:ROLE_COLORS.geometry,selector:selector(bad)}});
   if(mutations&&mutation.length)colors.push({kind:'color',params:{color:ROLE_COLORS.mutation,selector:selector(mutation)}});
  }
  const nodes=[{kind:'transform',params:{matrix:toMvsMatrix(a.matrix)}},
   {kind:'component',ref:'body_'+id,params:{selector:'all'},children:[{kind:'representation',params:{type:style},children:[...colors,{kind:'opacity',params:{opacity:modelOpacity(id,{reference,active,visible},display)}}]},{kind:'tooltip',params:{text:sampleLabel(record)}}]}];
  children.push({kind:'download',params:{url:urlFor(record)},children:[{kind:'parse',params:{format:'pdb'},children:[{kind:'structure',ref:'rna_'+id,params:{type:'model',model_index:0},children:nodes}]}]});
 }
 return {metadata:{version:'1.0',timestamp:new Date().toISOString(),title:'tRNA comparison'},root:{kind:'root',children}};
}

export function focusResidue(viewer,structure,record,index,lib,{zoom=true}={}){
 const selector=selectionFor(record,index);if(!selector||!structure)return false;
 const Loci=lib.structure.StructureElement.Loci,loci=Loci.fromSchema(structure,selector);if(Loci.isEmpty(loci))return false;
 viewer.structureInteractivity({action:'select'});
 viewer.plugin.managers.structure.focus.setFromLoci(loci);
 if(zoom)viewer.plugin.managers.camera.focusLoci(loci,{minRadius:10,extraRadius:6,durationMs:300});
 return true;
}

export function displaySettings(value={}){
 const ghost=typeof value.ghost==='string'&&/^(auto|none|[A-Za-z0-9_-]{1,100})$/.test(value.ghost)?value.ghost:'auto';
 return {ghost,opacity:Number.isFinite(value.opacity)?Math.max(0,Math.min(1,value.opacity)):.6,otherDetails:value.otherDetails===true};
}
export function modelOpacity(id,selection,value={}){
 const settings=displaySettings(value),ghost=settings.ghost==='auto'?(selection.reference!==selection.active?selection.reference:null):settings.ghost==='none'?null:settings.ghost;
 return id===ghost?settings.opacity:1;
}
export function localDetailTargets(alignment,selection,index,includeOthers=false){
 const targets=selection.visible.includes(selection.active)?[{id:selection.active,index}]:[],skipped=[];
 if(!includeOthers||!targets.length)return {targets,skipped};
 const anchor=alignment?.models[selection.active]?.correspondence?.find(p=>p.sequence_index===index);
 for(const id of selection.visible){if(id===selection.active)continue;const pair=anchor&&alignment?.models[id]?.correspondence?.find(p=>p.reference_sequence_index===anchor.reference_sequence_index);if(pair)targets.push({id,index:pair.sequence_index});else skipped.push(id)}
 return {targets,skipped};
}
const LOCAL_DETAIL_TAG='rna-comparison-local-detail';
export class LocalDetailLayer{
 constructor(viewer,lib){this.viewer=viewer;this.lib=lib}
 async clear(){const state=this.viewer.plugin.state.data,refs=[...state.cells.values()].filter(c=>c.transform.tags?.includes(LOCAL_DETAIL_TAG)).map(c=>c.transform.ref);if(!refs.length)return;const update=state.build();for(const ref of refs)update.delete(ref);await update.commit()}
 async replace(targets,stillCurrent=()=>true){
  await this.clear();if(!stillCurrent())return;
  const {Loci,Bundle}=this.lib.structure.StructureElement,builder=this.viewer.plugin.builders.structure;
  try{for(const t of targets){
   if(!stillCurrent())break;const selector=selectionFor(t.record,t.index);if(!selector||!t.structure||!t.ref)continue;
   const site=Loci.fromSchema(t.structure,selector);if(Loci.isEmpty(site))continue;
   const local=Loci.extendToWholeResidues(Loci.extendToRadius(site,5));
   const component=await builder.tryCreateComponent(t.ref,{type:{name:'bundle',params:Bundle.fromLoci(local)},nullIfEmpty:true,label:'局部 · '+sampleLabel(t.record)},'rna-local-'+t.id,[LOCAL_DETAIL_TAG]);
   if(!stillCurrent())break;if(!component)continue;
   await builder.representation.addRepresentation(component,{type:'ball-and-stick',typeParams:{alpha:t.opacity,sizeFactor:.18,sizeAspectRatio:.7,adjustCylinderLength:true},color:'element-symbol',colorParams:{carbonColor:{name:'uniform',params:{value:parseInt(t.color.slice(1),16)}},lightness:0}},{tag:'rna-local-atoms'});
  }}catch(error){await this.clear();throw error}
  if(!stillCurrent())await this.clear();
 }
}
