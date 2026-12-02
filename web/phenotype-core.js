// Measured assay data and model energy have distinct sources and units.
const number=value=>typeof value==='number'&&Number.isFinite(value)?value:typeof value==='string'&&value.trim()!==''&&Number.isFinite(Number(value))?Number(value):null;
export function phenotypeMetrics(result){
 const metadata=result?.record?.metadata||{};let p=metadata.phenotype??metadata.phenotype_json;
 if(typeof p==='string'){try{p=JSON.parse(p)}catch{return null}}
 if(!p||typeof p!=='object'||Array.isArray(p)||typeof p.sequence!=='string'||p.sequence.replaceAll('T','U')!==result?.sequence)return null;
 const nonnegative=value=>{const n=number(value);return n!==null&&n>=0?n:null};
 const mean=nonnegative(p.mean),sd=nonnegative(p.sd),n=nonnegative(p.n),background=nonnegative(p.background),net=mean!==null&&background!==null?Number((mean-background).toFixed(10)):null;
 const b=p.baseline,bm=nonnegative(b?.mean),bg=nonnegative(b?.background),denominator=bm!==null&&bg!==null?bm-bg:null;
 const matched=!!p.condition_id&&p.condition_id===b?.condition_id;
 return {...p,mean,sd,n,background,background_sd:nonnegative(p.background_sd),background_n:nonnegative(p.background_n),net,fold:matched&&denominator>0&&net!==null?net/denominator:null};
}
export function energyMetrics(result,backend,reference){
 const t=result?.thermodynamics||{},energy=value=>{const n=number(value);return n!==null&&Math.abs(n)<10000?n:null};
 const current=energy(t.structure_evaluation_kcal_mol?.[backend]),mfe=energy(t.mfe_kcal_mol),ref=energy(reference?.thermodynamics?.mfe_kcal_mol);
 return {current,mfe,gap:current!==null&&mfe!==null?Number((current-mfe).toFixed(6)):null,deltaMfe:mfe!==null&&ref!==null?Number((mfe-ref).toFixed(6)):null,temperature:number(t.temperature_celsius)};
}

export function tableText(panel,selected='all'){
 const fields=['id','sequence','cca_mode','position_labels','study','family','scaffold','sequence_status','sequence_source','phenotype_json','interpretation'];
 const cell=x=>'"'+String(x??'').replaceAll('"','""')+'"';
 const rows=panel.records.filter(r=>selected==='all'||r.id===selected);
 return [fields.join('\t'),...rows.map(r=>{const m=r.metadata;return [r.id,r.sequence,'feature',r.position_labels.join(' '),m.study,m.family,m.scaffold,m.sequence_status,m.sequence_source,JSON.stringify(m.phenotype),m.interpretation].map(cell).join('\t')})].join('\n')+'\n';
}

export function comparisonRows(results,reference){
 return results.flatMap(r=>{const p=phenotypeMetrics(r);return Object.keys(r.structures||{}).map(backend=>{const e=energyMetrics(r,backend,reference);return {id:r.id,sequence:r.sequence,structure:backend,project:r.project||'',readthrough_wt_egfp_pct:p?.mean??null,sd:p?.sd??null,n:p?.n??null,minus_ncaa_pct:p?.background??null,net_percentage_points:p?.net??null,fold_to_trna_star_same_condition:p?.fold??null,condition_id:p?.condition_id??'',condition:p?.condition??'',energy_kcal_mol:e.current,mfe_kcal_mol:e.mfe,gap_kcal_mol:e.gap,delta_mfe_to_reference_kcal_mol:e.deltaMfe,temperature_celsius:e.temperature,sequence_status:r.record?.metadata?.sequence_status||'',source:p?.source||''}})});
}
export function comparisonTsv(rows){
 if(!rows.length)return '';
 const cell=value=>{let s=String(value??'');if(typeof value==='string'&&/^[=+@-]/.test(s))s="'"+s;return '"'+s.replaceAll('"','""')+'"'};
 const keys=Object.keys(rows[0]);return '\ufeff'+[keys.join('\t'),...rows.map(r=>keys.map(k=>cell(r[k])).join('\t'))].join('\n')+'\n';
}
