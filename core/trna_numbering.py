"""Local, provenance-bound Sprinzl annotations; saved predictions stay immutable."""
from pathlib import Path
import hashlib,json,os,re,signal,subprocess,sys,threading,csv,io,uuid

COMMIT='543728234375d126a5669df8078970f0d5f7b55c'
METHOD='sprinx_bounded_structural_numbering_v2'

def validate_mapping(sequence,labels,anticodon=None):
 if not isinstance(labels,list) or len(labels)!=len(sequence) or any(not isinstance(x,str) or not re.fullmatch(r'(?:-?\d{1,3}[a-zA-Z]?|e\d{1,2})',x) for x in labels) or len(set(labels))!=len(labels):raise ValueError('编号必须完整、唯一，并使用合法 Sprinzl 标签')
 if not all(x in labels for x in ['34','35','36']):raise ValueError('编号缺少反密码子34–36')
 anti=[labels.index(x)+1 for x in ['34','35','36']]
 if anti!=list(range(anti[0],anti[0]+3)) or (anticodon and anti!=anticodon):raise ValueError('编号与已确认的反密码子输入位置不一致')
 if sequence.endswith('CCA') and labels[-3:]!=['74','75','76']:raise ValueError('成熟 CCA 应映射到74–76')
 return labels

def combine_candidates(sequence,candidates,anticodon=None):
 valid=[];rejected=[]
 for c in candidates:
  try:validate_mapping(sequence,c.get('labels'),anticodon);valid.append(c)
  except ValueError as e:rejected.append({'model':c.get('model'),'reason':str(e)})
 if not valid:raise ValueError('本地模型未得到完整且与反密码子相容的编号；请核对序列/反密码子。'+json.dumps(rejected,ensure_ascii=False))
 labels=valid[0]['labels'];disagreements=[i+1 for i,x in enumerate(labels) if any(c['labels'][i]!=x for c in valid[1:])]
 reasons=sorted({r for c in valid for r in c.get('review_reasons',[])})
 uncertain=sorted(set(disagreements)|{i for c in valid for i in c.get('uncertain_positions',[])})
 return {'status':'model_consensus' if len({c['model'] for c in valid})>=2 and not disagreements and not reasons else 'needs_review','labels':labels,'disagreements':disagreements,'uncertain_positions':uncertain,'review_reasons':reasons,'candidates':valid,'rejected':rejected,'biologically_validated':False,'anticodon_positions':[labels.index(x)+1 for x in ['34','35','36']]}

class NumberingStore:
 def __init__(self,comparison,install=None):
  self.comparison=comparison;self.install=Path(install or os.environ.get('TRNA_TOOLS_DIR') or Path(__file__).resolve().parents[1]);self.lock=threading.Lock()
 def export(self,body):
  if set(body)-{'job_id','context_sha256','parent_sha256'}:raise ValueError('Unknown numbering export field')
  value=self.handle({**body,'action':'get'})
  if not value.get('labels'):raise ValueError('请先完成本地编号')
  job=self.comparison._context(body);parent=job['reference'];position=job.get('options',{}).get('comparison_mode')=='position';items=[('parent tRNA',parent,None)]+[(r['id'],r['record'],i) for i,r in enumerate(job['items']) if r['status']=='completed']
  output=io.StringIO();writer=csv.writer(output,delimiter='\t',lineterminator='\n');writer.writerow(['sequence_id','input_position','nucleotide','sprinzl','numbering_uncertain','display_only_cca','numbering_status','biologically_validated','method']);count=0;skipped=[]
  for name,record,index in items:
   sequence=record.get('display_sequence') or record['sequence'];mapping=None
   if record['sequence']==parent['sequence'] or position and len(record['sequence'])==len(parent['sequence']):mapping={i:i for i in range(1,len(sequence)+1)}
   elif index is not None:
    result=self.comparison.jobs.item(job['id'],index);c=result.get('reference_comparison') or {}
    if not c.get('alignment_ambiguous'):mapping={int(i):j for i,j in c.get('variant_to_reference',{}).items()}
   if not mapping:skipped.append(name);continue
   for i,base in enumerate(sequence,1):
    j=mapping.get(i);label=value['labels'][j-1] if j and j<=len(value['labels']) else ''
    writer.writerow([name,i,base,label,str(j in value.get('uncertain_positions',[])).lower(),str(i>len(record['sequence'])).lower(),value['status'],'false',value['method']]);count+=1
  raw=output.getvalue().encode('utf8');digest=hashlib.sha256(raw).hexdigest();folder=self.comparison.tertiary.state_root/'numbering/exports'/job['id'];folder.mkdir(parents=True,exist_ok=True);path=folder/('sprinzl-'+digest[:12]+'.tsv')
  if path.exists():
   if path.read_bytes()!=raw:raise RuntimeError('既有编号导出内容不一致')
  else:
   temporary=path.with_name(path.name+'.'+uuid.uuid4().hex+'.tmp')
   with temporary.open('xb') as stream:stream.write(raw);stream.flush();os.fsync(stream.fileno())
   os.replace(temporary,path)
  return {'path':str(path),'rows':count,'skipped':skipped,'sha256':digest,'status':value['status']}
 def handle(self,body):
  if set(body)-{'job_id','context_sha256','parent_sha256','action'}:raise ValueError('Unknown numbering field')
  job=self.comparison._context(body)
  if not job or not job.get('reference'):raise ValueError('当前任务没有亲本；请先提供编号基准序列')
  record=job['reference'];mature=record.get('display_sequence') or record['sequence']
  if not mature.endswith('CCA'):mature+='CCA'
  if not 30<=len(mature)<=150:raise ValueError('本地编号支持30–150nt成熟tRNA，不截断输入')
  if body.get('parent_sha256')!=record['sequence_sha256']:raise RuntimeError('编号基准序列已变化')
  action=body.get('action')
  if action not in ['get','run']:raise ValueError('Invalid numbering action')
  annotation=self.comparison._read_annotation(record)
  confirmed=annotation['positions'] if annotation['status']=='confirmed' else None
  fingerprint=hashlib.sha256(json.dumps([METHOD,COMMIT,record['sequence_sha256'],mature,confirmed]).encode()).hexdigest()
  root=self.comparison.tertiary.state_root/'numbering';path=root/(fingerprint+'.json')
  def cached():
   if not path.exists():return None
   value=json.loads(path.read_text(encoding='utf8'))
   if value.get('sequence')!=mature or value.get('parent_sha256')!=record['sequence_sha256'] or value.get('sprinx_commit')!=COMMIT:raise ValueError('编号缓存身份不一致')
   validate_mapping(mature,value.get('labels'),confirmed)
   for source in value.get('provenance',[]):
    source_path=Path(source['file']).resolve()
    if not source_path.is_relative_to(self.install.resolve()) or hashlib.sha256(source_path.read_bytes()).hexdigest()!=source['sha256']:raise RuntimeError('编号模型文件已变化，请核对本地环境')
   return value
  previous=cached()
  if previous:return previous
  if action=='get':return {'status':'not_numbered','parent_sha256':record['sequence_sha256'],'method':METHOD}
  python=Path(os.environ.get('TRNA_SPRINX_PYTHON') or sys.executable);tool=Path(os.environ.get('TRNA_CMALIGN') or 'cmalign')
  if not python.is_file() or not tool.is_file():raise ValueError('本地 Sprinx / Infernal 尚未配置；请设置 TRNA_SPRINX_PYTHON 与 TRNA_CMALIGN')
  with self.lock:
   previous=cached()
   if previous:return previous
   tmp=self.install/'tmp/sprinx';tmp.mkdir(parents=True,exist_ok=True)
   env={**os.environ,'PATH':str(tool.parent)+os.pathsep+os.environ.get('PATH',''),'TMPDIR':str(tmp),'PYTHONDONTWRITEBYTECODE':'1','OPENBLAS_NUM_THREADS':'1'}
   process=subprocess.Popen([str(python),'-B',str(Path(__file__).with_name('trna_numbering_worker.py')),str(self.install)],stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,env=env,start_new_session=True)
   try:out,err=process.communicate(json.dumps({'sequence':mature,'anticodon':confirmed}),timeout=90)
   except subprocess.TimeoutExpired:
    os.killpg(process.pid,signal.SIGKILL);process.communicate();raise ValueError('本地编号超时，未写入编号')
   if process.returncode:raise ValueError('本地编号失败：'+err[-900:])
   if self.comparison._read_annotation(record)['version']!=annotation['version']:raise RuntimeError('反密码子注释在编号期间已变化，请重试')
   result=json.loads(out);value=combine_candidates(mature,result['candidates'],confirmed)
   value.update(method=METHOD,sprinx_commit=COMMIT,parent_sha256=record['sequence_sha256'],sequence=mature,source='local_Sprinx_Infernal_with_bounded_D_fold',provenance=result['provenance'],diagnostic_candidates=result.get('diagnostic_candidates',[]),input_length=len(record['sequence']),annotation_version=annotation['version'])
   from trna_tertiary import atomic_json
   root.mkdir(parents=True,exist_ok=True);atomic_json(path,value);return value
