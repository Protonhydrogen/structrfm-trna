"""Resolve batch requests from saved analysis records, never from stale UI text."""
import hashlib
from trna_tertiary import mature_input,BACKBONE,GUARDED,NATIVE,model_identity,digest
from trna_backbone import consensus_stems,audit_backbone

class TertiaryBatch:
    def __init__(self,jobs,tertiary):
        self.jobs=jobs;self.tertiary=tertiary;self.template_cache={};tertiary.secondary_provider=self.evidence_for;tertiary.secondary_validator=self.validate_evidence;tertiary.template_provider=self.template_for
    def _template(self,job,sequence):
        parent=job.get('reference');parent_seq=mature_input(parent['sequence'])[1] if parent else sequence
        if parent_seq!=sequence and job.get('options',{}).get('comparison_mode')!='position':raise ValueError('模板辅助重算需要明确的等长逐位比较。')
        rows=[r for r in self.tertiary.records.values() if r['sequence']==parent_seq and r.get('stereochemistry_guard')==GUARDED]
        for record in rows:
            try:
                raw,_,_=self.tertiary._pdb(record['id']);sha=digest(raw);key=(sha,job['id'])
                if key in self.template_cache:return dict(self.template_cache[key])
                result=self.jobs.item(job['id'],'reference' if parent else next(i for i,v in enumerate(job['items']) if mature_input(v['record']['sequence'])[1]==sequence))
                stems=consensus_stems(result['structures'],result['sequence'])['stems']
                if not audit_backbone(raw,stems)['passed']:continue
                value={'id':record['id'],'path':str(self.tertiary._folder(record['id'])/'model_1.pdb'),'pdb_sha256':sha,'sequence':parent_seq,'source':'checked predicted analysis-reference template; may be cross-scaffold homologous refinement; not experimental or an ancestry claim'}
                self.template_cache[key]=value;return dict(value)
            except (ValueError,KeyError,OSError,StopIteration):continue
        raise ValueError('需要已通过骨架/旋向检查的亲本模板，当前没有可用模板。')
    def template_for(self,sequence,evidence):return self._template(self._job(evidence),sequence)
    def validate_evidence(self,sequence,evidence):
        if not isinstance(evidence,dict):raise ValueError('Invalid secondary evidence')
        job=self._job(evidence)
        expected=self.evidence(job,sequence)
        if evidence!=expected:raise ValueError('二级茎区依据与已保存分析不一致。')
        return expected
    def evidence(self,job,sequence):
        raw=None
        for i,value in enumerate(job['items']):
            try:matches=mature_input(value['record']['sequence'])[1]==sequence
            except ValueError:continue
            if matches and value['status']=='completed':raw=i;break
        if raw is None and job.get('reference') and mature_input(job['reference']['sequence'])[1]==sequence:raw='reference'
        if raw is None:raise ValueError('该序列尚无已完成二级结构结果。')
        result=self.jobs.item(job['id'],raw);evidence=consensus_stems(result.get('structures',{}),result['sequence'])
        if self.tertiary._generation_method()==NATIVE:
            evidence.update(job_id=job['id'],context_sha256=job['input_sha256'],sequence_sha256=hashlib.sha256(sequence.encode()).hexdigest(),protocol='native_zfold_qc_only_v1')
            return evidence
        template=self._template(job,sequence)
        evidence.update(job_id=job['id'],context_sha256=job['input_sha256'],sequence_sha256=hashlib.sha256(sequence.encode()).hexdigest(),template_id=template['id'],template_pdb_sha256=template['pdb_sha256'],protocol='template_refine_v2_2')
        return evidence
    def evidence_for(self,sequence):
        for row in self.jobs.list():
            try:return self.evidence(self.jobs.get(row['id']),sequence)
            except (ValueError,KeyError,FileNotFoundError):continue
        raise ValueError('请先完成该序列至少两种方法的二级结构分析。')
    def _job(self,body):
        job=self.jobs.get(body.get('job_id'))
        if body.get('context_sha256')!=job.get('input_sha256'):raise RuntimeError('分析上下文已变化，请刷新。')
        return job
    def _rows(self,job):
        rows=[{'id':v['id'],'sequence':v['record']['sequence'],'status':v['status']} for v in job['items']]
        if job.get('reference'):rows.append({'id':'parent tRNA','sequence':job['reference']['sequence'],'status':job.get('reference_status')})
        return rows
    def _models(self,rows,catalog,job=None):
        method=catalog['generation_method'];by_seq={}
        for record in catalog['records']:
            if record['structure_method']==method:
                previous=by_seq.get(record['sequence'])
                if not previous or record['status']=='completed':by_seq[record['sequence']]=record
        values=[]
        for row in rows:
            try:sequence=mature_input(row['sequence'])[1]
            except ValueError:continue
            if method==BACKBONE:
                try:expected_id=model_identity(sequence,method,self.evidence(job,sequence))
                except ValueError:continue
                model=next((r for r in catalog['records'] if r['id']==expected_id),None)
            else:model=by_seq.get(sequence)
            if model:values.append({'sample_id':row['id'],**model})
        return values
    def status(self,body):
        job=self._job(body);catalog=self.tertiary.catalog();items=self._models(self._rows(job),catalog,job)
        unique={v['id']:v for v in items}
        return {'job_id':job['id'],'project':job.get('project','test'),'queue':catalog['queue'],
            'items':items,'counts':{status:sum(v['status']==status for v in unique.values()) for status in ['completed','candidate','queued','running','cancelling','failed','cancelled','invalid']}}
    def generate(self,body):
        if not self.tertiary.enabled:raise RuntimeError('三维生成服务未就绪。')
        if set(body)-{'job_id','context_sha256','ids','target'}:raise ValueError('Unknown batch generation field')
        job=self._job(body);rows=self._rows(job);ids=body.get('ids');target=body.get('target')
        if ids is not None:
            if target is not None or not isinstance(ids,list) or not 1<=len(ids)<=128 or any(not isinstance(x,str) for x in ids) or len(set(ids))!=len(ids):raise ValueError('请选择1–128条不重复的序列。')
            selected=[]
            for name in ids:
                matches=[r for r in rows if r['id']==name]
                if len(matches)!=1:raise ValueError('当前任务没有唯一的序列：'+name)
                selected.append(matches[0])
        elif target=='missing':selected=rows
        else:raise ValueError('请提供序列 ids，或 target=missing 生成当前任务的待完成结构。')
        prepared=[];skipped=[];seen=set()
        reference=job.get('reference',{}).get('sequence')
        for row in selected:
            if row['status']!='completed':skipped.append({'id':row['id'],'reason':'二级分析尚未完成'});continue
            try:_,sequence=mature_input(row['sequence'])
            except ValueError as e:skipped.append({'id':row['id'],'reason':str(e)});continue
            if sequence in seen:continue
            seen.add(sequence)
            evidence={}
            if self.tertiary._generation_method() in [BACKBONE,NATIVE]:
                try:evidence={'stem_evidence':self.evidence(job,sequence)}
                except ValueError as e:skipped.append({'id':row['id'],'reason':str(e)});continue
            prepared.append({'id':row['id'],'sequence':row['sequence'],**({'reference_sequence':reference} if reference else {}),**evidence})
        # Hold the store lock throughout registration so the scheduler only sees
        # the fully registered batch. Each sequence/method is still idempotent.
        with self.tertiary.lock:
            self.tertiary.scheduler.require_owner()
            for record in prepared:
                try:self.tertiary.generate(record)
                except ValueError as e:skipped.append({'id':record['id'],'reason':str(e)})
        return {'accepted':True,'requested_unique':len(prepared),'skipped':skipped,**self.status(body)}
    def control(self,body):
        if set(body)-{'job_id','context_sha256','action'}:raise ValueError('Unknown queue field')
        action=body.get('action','status')
        if action not in ['status','pause','resume','cancel']:raise ValueError('Unknown queue action')
        state=self.status(body)
        if action=='status':return state
        self.tertiary.queue_control({r['id'] for r in state['items']},action)
        return self.status(body)
