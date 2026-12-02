"""Runs only in the separate Sprinx environment. Never imports structRFM."""
import hashlib,json,sys
import RNA
from pathlib import Path
from sprinx.common import cmalign_one,finalize_structure,sprinzl_map_from_alignment,StructureCorrections,package_data_path
from sprinx.mito import process_mito_record

def anchored_candidate(sequence,labels,anticodon):
 """Bound local D-arm folding by supported acceptor/C/T stems, never by a motif hit."""
 def arm(keys):
  pos=[next((i for i in range(len(sequence)) if labels.get(i)==str(k)),None) for k in keys]
  return pos if None not in pos and pos==list(range(pos[0],pos[0]+len(pos))) else None
 c5,c3,t5,t3=[arm(keys) for keys in [range(27,32),range(39,44),range(49,54),range(61,66)]]
 if any(x is None for x in [c5,c3,t5,t3]):return None
 n=len(sequence);a5=list(range(7));a3=list(range(n-11,n-4));wc={'AU','UA','GC','CG','GU','UG'}
 pairs=lambda x,y:list(zip(x,reversed(y)))
 anchors=pairs(a5,a3)+pairs(c5,c3)+pairs(t5,t3)
 scores=[sum(sequence[i]+sequence[j] in wc for i,j in pairs(x,y)) for x,y in [(a5,a3),(c5,c3),(t5,t3)]]
 if scores[0]<5 or scores[1]<3 or scores[2]<4 or not 7<c5[0]<c5[-1]<c3[0]<c3[-1]<t5[0]<t5[-1]<t3[0]<t3[-1]<a3[0]:return None
 span=sequence[7:c5[0]];fold,energy=RNA.fold_compound(span).mfe();pt=RNA.ptable(fold);d_pairs=sum(j>i+1 for i,j in enumerate(pt[1:]))
 if energy>=0 or d_pairs<2:return None
 db=['.']*n
 for i,j in anchors:db[i]='(';db[j]=')'
 db[7:c5[0]]=fold
 ss=''.join(db);synthetic={'aligned_seq':sequence,'ss_cons':ss.replace('.','_')}
 mapped=sprinzl_map_from_alignment(synthetic,anticodon,corrections=StructureCorrections(0,False,True),header='bounded_local_D')
 loop_positions=[i+8 for i,c in enumerate(fold) if c=='.' and any(pt[k+1]>i+1>k+1 for k in range(i))]
 short=bool(loop_positions and len(loop_positions)<6)
 return {'labels':[mapped.get(i) for i in range(n)],'structure':ss,'pipeline':'workbench_bounded_D_fold_with_CM_C_T_and_acceptor_anchors','anchor_compatible_pairs':{'acceptor':scores[0],'anticodon':scores[1],'T':scores[2]},'local_D_energy_kcal_mol':energy,'local_D_pairs':d_pairs,'biologically_validated':False,'uncertain_positions':loop_positions if short else [],'review_reasons':['短 D 环的 Sprinzl 缺位选择依赖启发式，须与可靠同源模板核对'] if short else []}

def main():
 root=Path(sys.argv[1]);request=json.load(sys.stdin);sequence=request['sequence'];positions=request.get('anticodon');anti=''.join(sequence[i-1] for i in positions) if positions else None
 commit='543728234375d126a5669df8078970f0d5f7b55c'
 models=[('bacterial_general',Path(package_data_path('mito_cm','canonical','TRNAinf-bact.cm'))),('eukaryotic_general',root/'sources'/('sprinx-'+commit)/'data/mito/TRNAinf-euk.cm')]
 candidates=[];provenance=[];diagnostic=[]
 for name,path in models:
  raw=path.read_bytes();alignment=cmalign_one('query',sequence,str(path))
  provenance.append({'model':name,'sha256':hashlib.sha256(raw).hexdigest(),'file':str(path)})
  if alignment is None:continue
  final,structure=finalize_structure(alignment)
  if final!=sequence:continue
  try:labels=sprinzl_map_from_alignment(alignment,anti,corrections=StructureCorrections(1,True,True),header='query')
  except (ValueError,IndexError,KeyError) as e:
   candidates.append({'model':name,'labels':[],'error':str(e)});continue
  anchor=anti or ''.join(sequence[i] for i in range(len(sequence)) if labels.get(i) in ['34','35','36'])
  full=process_mito_record(('query anticodon='+anchor,sequence,[str(path)],{},False,StructureCorrections(1,True,True)))
  rows=full.get('rows') or []
  original={'model':name,'labels':[r['sprinzl_position'] for r in rows],'structure':''.join(r['structure'] for r in rows),'arm_loss_call':rows[0]['arm_loss_call'] if rows else None,'pipeline':'upstream_arm_diagnosis_and_RNAfold_patch','raw_alignment':alignment['raw_sto'],'unpatched_labels':[labels.get(i) for i in range(len(sequence))]}
  diagnostic.append(original);bounded=anchored_candidate(sequence,labels,anchor)
  candidates.append({'model':name,**bounded} if bounded else original)
 print(json.dumps({'candidates':candidates,'provenance':provenance,'diagnostic_candidates':diagnostic}))
if __name__=='__main__':main()
