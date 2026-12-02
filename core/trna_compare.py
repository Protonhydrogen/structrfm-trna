"""Hash-bound rigid comparisons and parent annotations; never changes models."""
from __future__ import annotations
import json,re
import numpy as np
from trna_tertiary import atomic_json,digest,mature_input,registration_lock

def rigid_fit(mobile,reference):
    x=np.asarray(mobile,dtype=float);y=np.asarray(reference,dtype=float)
    if x.shape!=y.shape or x.ndim!=2 or x.shape[1]!=3 or len(x)<3 or not np.isfinite(x).all() or not np.isfinite(y).all():raise ValueError('至少需要3个有效对应C4′原子')
    xc=x-x.mean(0);yc=y-y.mean(0)
    if np.linalg.matrix_rank(xc,tol=1e-7)<2 or np.linalg.matrix_rank(yc,tol=1e-7)<2:raise ValueError('对应点共线，无法确定三维旋转')
    u,_,vt=np.linalg.svd(xc.T@yc);sign=np.eye(3);sign[-1,-1]=1 if np.linalg.det(u@vt)>0 else -1
    row_rotation=u@sign@vt;rotation=row_rotation.T;translation=y.mean(0)-x.mean(0)@row_rotation
    transformed=x@row_rotation+translation;distances=np.linalg.norm(transformed-y,axis=1)
    matrix=np.eye(4);matrix[:3,:3]=rotation;matrix[:3,3]=translation
    return {'rotation':rotation.tolist(),'translation':translation.tolist(),'matrix':matrix.flatten().tolist(),
            'rmsd':float(np.sqrt(np.mean(distances**2))),'displacement':distances.tolist()}

def c4_coordinates(raw,residue_map):
    points={}
    for line in raw.decode('ascii').splitlines():
        if line.startswith('ATOM  ') and line[12:16].strip()=="C4'":
            key=(line[21].strip(),int(line[22:26]),line[26].strip())
            if key in points:raise ValueError('重复C4′原子')
            xyz=np.array([float(line[a:b]) for a,b in [(30,38),(38,46),(46,54)]])
            if not np.isfinite(xyz).all():raise ValueError('无效C4′坐标')
            points[key]=xyz
    return {r['sequence_index']:points[(r['auth_asym_id'],r['auth_seq_id'],r.get('insertion_code',''))]
            for r in residue_map if (r['auth_asym_id'],r['auth_seq_id'],r.get('insertion_code','')) in points}

class ComparisonStore:
    def __init__(self,tertiary,jobs):self.tertiary=tertiary;self.jobs=jobs
    def _context(self,body):
        name=body.get('job_id')
        if name is None:return None
        if not isinstance(name,str) or not re.fullmatch('[0-9a-f]{32}',name):raise ValueError('Invalid job ID')
        job=self.jobs.get(name)
        if body.get('context_sha256')!=job.get('input_sha256'):raise RuntimeError('分析上下文已变化，请刷新')
        return job
    def _parent(self,job):
        if not job or not job.get('reference'):return None
        parent=job['reference'];_,mature=mature_input(parent['sequence'])
        return parent,mature
    def references(self,body):
        if set(body)-{'job_id','context_sha256','action','ids','reference','expected_version'}:raise ValueError('Unknown reference field')
        job=self._context(body)
        if not job or job.get('options',{}).get('comparison_mode')!='position':raise ValueError('需要已确认逐位对应的分析任务')
        root=self.tertiary.state_root/'comparison-references';path=root/(job['id']+'.json')
        def read():
            value=json.loads(path.read_text()) if path.exists() else {'version':0,'context_sha256':job['input_sha256'],'mappings':{}}
            if value['context_sha256']!=job['input_sha256']:raise RuntimeError('参考设置上下文已变化')
            return value
        if body.get('action','get')=='get':return read()
        if body.get('action')!='set':raise ValueError('Unknown reference action')
        ids=body.get('ids')
        if not isinstance(ids,list) or not 1<=len(ids)<=128 or any(not isinstance(i,str) for i in ids) or len(set(ids))!=len(ids):raise ValueError('需要1–128个不重复样本名称')
        rows={r['id']:r for r in [*(v['record'] for v in job['items']),*([job['reference']] if job.get('reference') else [])]}
        if any(i not in rows for i in ids) or body.get('reference') not in rows:raise ValueError('参考和样本必须来自当前保存任务')
        ref=rows[body['reference']];seq=mature_input(ref['sequence'])[1]
        root.mkdir(parents=True,exist_ok=True)
        with self.tertiary.lock,registration_lock(root):
            value=read()
            if type(body.get('expected_version'))!=int or body['expected_version']!=value['version']:raise RuntimeError('参考设置已更新，请重新检查')
            mappings={**value['mappings'],**{i:{'sample_id':i,'sequence':mature_input(rows[i]['sequence'])[1],'reference_id':ref['id'],'reference_sequence':seq,'reference_sha256':digest(seq.encode())} for i in ids}}
            by_sequence={}
            for m in mappings.values():
                previous=by_sequence.setdefault(m['sequence'],m['reference_sequence'])
                if previous!=m['reference_sequence']:raise ValueError('同序列别名不能使用冲突的参考')
            value={**value,'version':value['version']+1,'mappings':mappings};atomic_json(path,value);return value
    def _mutation_parent(self,job,sequence):
        if job and job.get('options',{}).get('comparison_mode')=='position':
            settings=self.references({'job_id':job['id'],'context_sha256':job['input_sha256']})
            match=next((m for m in settings['mappings'].values() if m['sequence']==sequence),None)
            if match:return {'id':match['reference_id'],'sequence':match['reference_sequence']},match['reference_sequence']
        return self._parent(job)
    def _read_annotation(self,parent):
        sequence=parent['sequence'];sha=parent['sequence_sha256'];path=self.tertiary.state_root/'annotations'/(sha+'.json')
        if path.exists():
            value=json.loads(path.read_text(encoding='utf8'))
            if value.get('parent_sha256')!=sha or value.get('parent_sequence')!=sequence:raise ValueError('亲本注释身份不一致')
            self._positions(value.get('positions'),len(sequence));return value
        matches=[i+1 for i in range(len(sequence)-2) if sequence[i:i+3]=='CUA']
        return {'parent_sha256':sha,'parent_sequence':sequence,'positions':list(range(matches[0],matches[0]+3)) if len(matches)==1 else [],
                'status':'candidate' if len(matches)==1 else 'unassigned','source':'unique_parent_CUA_candidate' if len(matches)==1 else 'none','coordinate_system':'input','version':0}
    @staticmethod
    def _positions(positions,length):
        if not isinstance(positions,list) or len(positions)!=3 or any(type(i)!=int for i in positions) or positions!=list(range(positions[0],positions[0]+3)) or positions[0]<1 or positions[-1]>min(length,69):raise ValueError('反密码子必须是主体内3个连续输入位置')
    def annotation(self,body):
        if set(body)-{'job_id','context_sha256','parent_sha256','action','expected_version','positions'}:raise ValueError('Unknown annotation field')
        job=self._context(body);parent=self._parent(job)
        if parent is None:raise ValueError('当前任务没有明确亲本')
        record,_=parent
        if body.get('parent_sha256')!=record['sequence_sha256']:raise RuntimeError('亲本身份已变化')
        action=body.get('action')
        if action=='get':return self._read_annotation(record)
        if action!='save' or type(body.get('expected_version'))!=int:raise ValueError('Invalid annotation action/version')
        self._positions(body.get('positions'),len(record['sequence']))
        root=self.tertiary.state_root/'annotations';root.mkdir(parents=True,exist_ok=True)
        with self.tertiary.lock,registration_lock(root):
            previous=self._read_annotation(record)
            if previous['version']!=body['expected_version']:raise RuntimeError('注释已被修改，请刷新后重试')
            value={**previous,'positions':body['positions'],'version':previous['version']+1,'status':'confirmed','source':'user_confirmed_input_coordinates'}
            atomic_json(root/(record['sequence_sha256']+'.json'),value);return value
    def compare(self,body):
        if set(body)-{'job_id','context_sha256','ids','reference_id','fit','pdb_sha256'}:raise ValueError('Unknown comparison field')
        ids=body.get('ids');reference=body.get('reference_id');scope=body.get('fit','body')
        if not isinstance(ids,list) or not 1<=len(ids)<=8 or any(not isinstance(i,str) or not re.fullmatch('[A-Za-z0-9_-]+',i) for i in ids) or len(set(ids))!=len(ids) or reference not in ids:raise ValueError('请选择最多8份有效模型及叠合参考')
        if scope not in {'body','flanks','full'}:raise ValueError('Unknown fit range')
        hashes=body.get('pdb_sha256')
        if not isinstance(hashes,dict) or set(hashes)!=set(ids):raise ValueError('Model hashes required')
        job=self._context(body);parent=self._parent(job);records={};raws={};coordinates={}
        with self.tertiary.lock:
            self.tertiary._load_dynamic()
            for identity in ids:
                raw,audit,mapping=self.tertiary._pdb(identity);record=self.tertiary._record(identity)
                if hashes[identity]!=digest(raw):raise RuntimeError('三维模型已变化，请刷新')
                records[identity]={**record,**mapping};raws[identity]=raw;coordinates[identity]=c4_coordinates(raw,mapping['residue_map'])
        sequences={r['sequence'] for r in records.values()};known=False
        if job and parent and job.get('options',{}).get('comparison_mode')=='position':
            allowed={parent[1]}
            for item in job['items']:
                try:_,sequence=mature_input(item['record']['sequence'])
                except ValueError:continue
                allowed.add(sequence)
            known=sequences<=allowed
        if len(sequences)>1 and not known:raise ValueError('缺少已确认的残基对应；同长度不能用于推断同源位置')
        if scope=='flanks' and not known:raise ValueError('当前任务没有已确认的窗口对应')
        annotation=self._read_annotation(parent[0]) if parent and known else None
        wanted=[i for i in range(1,73 if scope=='full' else 70) if scope!='flanks' or not 28<=i<=36]
        response={'reference_id':reference,'job_id':job['id'] if job else None,'context_sha256':job['input_sha256'] if job else None,
                  'fit':scope,'method':'C4_Kabsch_proper_rigid_v1','matrix_convention':'row-major 4x4; column homogeneous vectors; left multiplication',
                  'correspondence_basis':'saved_position_comparison' if known else 'identical_sequence','mutation_reference_id':parent[0]['id'] if parent and known else None,
                  'annotation':annotation,'models':{},'accuracy_validated':False}
        refmap={r['sequence_index']:r for r in records[reference]['residue_map']}
        for identity,record in records.items():
            common=sorted(set(coordinates[identity])&set(coordinates[reference]));fit_indices=[i for i in wanted if i in common]
            x=np.array([coordinates[identity][i] for i in fit_indices]);y=np.array([coordinates[reference][i] for i in fit_indices]);fitted=rigid_fit(x,y)
            if identity==reference:fitted.update(rotation=np.eye(3).tolist(),translation=[0.,0.,0.],matrix=np.eye(4).flatten().tolist(),rmsd=0.)
            rotation=np.array(fitted['rotation']);translation=np.array(fitted['translation']);mobilemap={r['sequence_index']:r for r in record['residue_map']}
            pairs=[{'sequence_index':i,'reference_sequence_index':i,'mobile':mobilemap[i],'reference':refmap[i],
                    'displacement_A':float(np.linalg.norm(coordinates[identity][i]@rotation.T+translation-coordinates[reference][i]))} for i in common]
            baseline=self._mutation_parent(job,record['sequence']) if known else None
            mutation=[i for i,(a,b) in enumerate(zip(baseline[1],record['sequence']),1) if a!=b] if baseline else []
            response['models'][identity]={'id':identity,'pdb_sha256':hashes[identity],'rotation':fitted['rotation'],'translation':fitted['translation'],'matrix':fitted['matrix'],
                'rmsd':fitted['rmsd'],'fit_count':len(fit_indices),'requested_fit_count':len(wanted),'fit_positions':fit_indices,
                'excluded':[{'sequence_index':i,'reason':'CCA_not_in_fit' if i>=70 else 'outside_selected_range' if i not in wanted else 'missing_C4'} for i in range(1,73) if i not in fit_indices],
                'correspondence':pairs,'mutation_positions':mutation,'mutation_reference_known':bool(baseline),
                'mutation_reference_id':baseline[0]['id'] if baseline else None,'mutation_reference_sequence':baseline[1] if baseline else None,
                'anticodon_positions':annotation['positions'] if annotation else [],'anticodon_status':annotation['status'] if annotation else 'unassigned'}
        return response
