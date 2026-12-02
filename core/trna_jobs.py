"""Durable single-worker jobs and self-describing scientific exports."""
from __future__ import annotations
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import queue
import re
import threading
import time
import uuid
import zipfile
import numpy as np
from trna_core import compare_records, pairs_from_dbn

def atomic_json(path,data):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    temp=path.with_name('.'+path.name+'.'+uuid.uuid4().hex+'.tmp')
    with temp.open('w',encoding='utf8') as f:
        json.dump(data,f,ensure_ascii=False,allow_nan=False,indent=2);f.flush();os.fsync(f.fileno())
    os.replace(temp,path)

def validate_options(raw):
    defaults={'device':'auto','checkpoints':['bpRNA1m','RNAStrAlign'],'include_per_nt':True,'include_similarity':False,'vienna':True,'comparison_mode':'alignment'}
    if not isinstance(raw,dict) or set(raw)-set(defaults):raise ValueError('Unknown analysis options')
    options={**defaults,**raw}
    if options['device'] not in {'auto','cpu','cuda'}:raise ValueError('device must be auto, cpu or cuda')
    if not isinstance(options['checkpoints'],list) or len(options['checkpoints'])>2 or len(set(options['checkpoints']))!=len(options['checkpoints']) or any(x not in {'bpRNA1m','RNAStrAlign'} for x in options['checkpoints']):raise ValueError('Unknown or duplicate secondary checkpoint')
    if options['comparison_mode'] not in {'alignment','position'}:raise ValueError('comparison_mode must be alignment or position')
    for k in ['include_per_nt','include_similarity','vienna']:
        if not isinstance(options[k],bool):raise ValueError(f'{k} must be boolean')
    return options

def array_difference(ref,alt,comparison):
    a=np.asarray(ref['cls'],dtype=np.float32);b=np.asarray(alt['cls'],dtype=np.float32)
    denom=float(np.linalg.norm(a)*np.linalg.norm(b))
    result={'cls_l2':float(np.linalg.norm(b-a)),'cls_cosine_similarity':float(np.dot(a,b)/denom) if denom else None,'per_nucleotide':None}
    if not comparison['alignment_ambiguous'] and 'nucleotide' in ref and 'nucleotide' in alt:
        result['per_nucleotide']=[{'variant_index':int(j),'reference_index':int(i),'embedding_l2':float(np.linalg.norm(alt['nucleotide'][j-1]-ref['nucleotide'][i-1]))} for j,i in comparison['variant_to_reference'].items()]
    return result

class JobStore:
    def __init__(self,root,engine):
        self.root=Path(root).resolve();self.root.mkdir(parents=True,exist_ok=True)
        self.engine=engine;self.jobs={};self.lock=threading.RLock();self.pending=queue.Queue();self.stopping=threading.Event()
        self.projects={'test':{'name':'test'}}
        self.project_file=self.root/'projects.json'
        if self.project_file.exists():
            saved=json.loads(self.project_file.read_text(encoding='utf8'))
            for name in saved:
                self._project_name(name);self.projects[name]={'name':name}
        for path in self.root.glob('*/job.json'):
            if not re.fullmatch('[0-9a-f]{32}',path.parent.name) or path.parent.is_symlink():continue
            try:
                job=json.loads(path.read_text(encoding='utf8'))
                if job['id']!=path.parent.name:continue
                job.setdefault('project','test')
                self._project_name(job['project']);self.projects.setdefault(job['project'],{'name':job['project']})
                if job['status'] in {'running','queued','cancelling'}:
                    job['status']='interrupted';job['error']='Service stopped before job completion; retry resumes incomplete records'
                    for item in job['items']:
                        if item['status']=='running':item['status']='pending'
                    if job.get('reference_status')=='running':job['reference_status']='pending'
                    atomic_json(path,job)
                self.jobs[job['id']]=job
            except (ValueError,KeyError,OSError):continue
        self.thread=threading.Thread(target=self._worker,name='structrfm-single-worker',daemon=True);self.thread.start()
    def _dir(self,name):
        if not isinstance(name,str) or not re.fullmatch('[0-9a-f]{32}',name):raise ValueError('Invalid job ID')
        path=self.root/name
        if path.resolve().parent!=self.root or path.is_symlink():raise ValueError('Invalid job directory')
        return path
    def _save(self,job):
        job['updated_at']=time.time();atomic_json(self._dir(job['id'])/'job.json',job)
    @staticmethod
    def _project_name(name):
        if not isinstance(name,str) or not name.strip() or name!=name.strip() or len(name)>80 or any(ord(c)<32 or c in '/\\' for c in name):raise ValueError('Project name must be1–80characters without path separators or controls')
        return name
    def create_project(self,name):
        self._project_name(name)
        with self.lock:
            if name not in self.projects and len(self.projects)>=128:raise ValueError('Project limit reached')
            self.projects.setdefault(name,{'name':name});atomic_json(self.project_file,list(self.projects))
        return {'name':name}
    def list_projects(self):
        with self.lock:
            return [{'name':name,'task_count':sum(j.get('project','test')==name for j in self.jobs.values())} for name in self.projects]
    def submit(self,records,options,reference=None,project='test'):
        options=validate_options(options)
        if not records:raise ValueError('No input records')
        if options['comparison_mode']=='position':
            if reference is None:raise ValueError('Position comparison requires a reference')
            for record in records:compare_records(reference,record,mode='position')
        self.create_project(project)
        name=uuid.uuid4().hex
        body={'records':records,'options':options,'reference':reference}
        job={'schema_version':1,'id':name,'project':project,'created_at':time.time(),'status':'queued','options':options,'reference':reference,'reference_status':'pending' if reference else None,'cancel_requested':False,'error':None,
             'input_sha256':hashlib.sha256(json.dumps(body,sort_keys=True,ensure_ascii=False).encode()).hexdigest(),'items':[{'id':r['id'],'status':'pending','record':r,'error':None} for r in records]}
        with self.lock:self.jobs[name]=job;self._save(job);self.pending.put(name)
        return self.get(name)
    def get(self,name):
        self._dir(name)
        with self.lock:
            if name not in self.jobs:raise KeyError('Job not found')
            return json.loads(json.dumps(self.jobs[name]))
    def list(self):
        with self.lock:
            return [{'id':j['id'],'project':j.get('project','test'),'created_at':j['created_at'],'updated_at':j['updated_at'],'status':j['status'],'total':len(j['items']),'completed':sum(i['status']=='completed' for i in j['items']),'error':j.get('error')} for j in sorted(self.jobs.values(),key=lambda j:j['created_at'],reverse=True)]
    def cancel(self,name):
        with self.lock:
            self.get(name);job=self.jobs[name]
            if job['status'] in {'running','queued','cancelling'}:job['cancel_requested']=True;job['status']='cancelling';self._save(job)
        return self.get(name)
    def retry(self,name):
        with self.lock:
            self.get(name);job=self.jobs[name]
            if job['status'] in {'running','queued','cancelling'}:raise ValueError('Job is already active')
            if all(i['status']=='completed' for i in job['items']) and job.get('reference_status') in {None,'completed'}:return self.get(name)
            for item in job['items']:
                if item['status']!='completed':item['status']='pending';item['previous_error']=item.get('error');item['error']=None
            if job.get('reference_status')!='completed' and job.get('reference'):job['reference_status']='pending'
            job.update(status='queued',cancel_requested=False,error=None);self._save(job);self.pending.put(name)
        return self.get(name)
    def _run_record(self,job,record,key):
        directory=self._dir(job['id'])/'items'/key;directory.mkdir(parents=True,exist_ok=True)
        # Derive variant labels only from an explicit reference map and an
        # unambiguous alignment. Preserve the original normalized job input.
        if key!='reference' and job.get('reference') and not any(p['position_label'] for p in record['position_map']):
            alignment=compare_records(job['reference'],record,mode=job['options'].get('comparison_mode','alignment'))
            if not alignment['alignment_ambiguous'] and any(p['position_label'] for p in job['reference']['position_map']):
                record=json.loads(json.dumps(record))
                for position in record['position_map']:
                    ref_index=alignment['variant_to_reference'].get(position['sequence_index'])
                    if ref_index is not None:
                        source=job['reference']['position_map'][ref_index-1]
                        position.update(position_label=source['position_label'],region=source['region'])
                record['position_mapping_source']='reference_alignment'
        result,arrays=self.engine.analyze(record,job['options'])
        for name,array in arrays.items():
            if not re.fullmatch('[a-zA-Z0-9_]+',name) or not np.isfinite(array).all():raise ValueError('Non-finite or invalid model feature output')
        if np.asarray(arrays['cls']).shape!=(768,):raise ValueError('Expected 768-dimensional CLS features')
        if 'nucleotide' in arrays and np.asarray(arrays['nucleotide']).shape!=(record['length_nt'],768):raise ValueError('Nucleotide feature coordinates differ from input')
        result['record']=record
        if key!='reference' and job.get('reference'):
            refdir=self._dir(job['id'])/'items'/'reference'
            reference=json.loads((refdir/'result.json').read_text(encoding='utf8'))
            comparison=compare_records(job['reference'],record,mode=job['options'].get('comparison_mode','alignment'))
            with np.load(refdir/'embeddings.npz',allow_pickle=False) as refarrays:comparison['embedding_difference']=array_difference(refarrays,arrays,comparison)
            comparison['structure_differences']={}
            if not comparison['alignment_ambiguous']:
                mapping=comparison['variant_to_reference']
                for backend,structure in result.get('structures',{}).items():
                    if backend not in reference.get('structures',{}):continue
                    refpairs={tuple(p) for p in pairs_from_dbn(reference['structures'][backend]['dot_bracket'])}
                    altpairs=pairs_from_dbn(structure['dot_bracket']);mapped={tuple(sorted((mapping[i],mapping[j]))) for i,j in altpairs if i in mapping and j in mapping}
                    gained=[p for p in altpairs if p[0] not in mapping or p[1] not in mapping or tuple(sorted((mapping[p[0]],mapping[p[1]]))) not in refpairs]
                    lost=sorted(refpairs-mapped)
                    comparison['structure_differences'][backend]={'pairs_lost_reference_coordinates':[list(p) for p in lost],'pairs_gained_variant_coordinates':gained,'base_pair_distance':len(lost)+len(gained)}
            result['reference_comparison']=comparison
            with np.load(refdir/'embeddings.npz',allow_pickle=False) as refarrays:arrays['delta_cls']=arrays['cls']-refarrays['cls']
        atomic_json(directory/'result.json',result)
        tmp=directory/('.embeddings-'+uuid.uuid4().hex+'.npz');np.savez_compressed(tmp,**arrays);os.replace(tmp,directory/'embeddings.npz')
        return result
    def _worker(self):
        while not self.stopping.is_set():
            try:name=self.pending.get(timeout=.15)
            except queue.Empty:continue
            try:
                with self.lock:
                    job=self.jobs[name]
                    if job['cancel_requested']:job['status']='cancelled';self._save(job);continue
                    job['status']='running';job['started_at']=time.time();self._save(job)
                if job.get('reference') and job['reference_status']!='completed':
                    with self.lock:job['reference_status']='running';self._save(job)
                    try:self._run_record(job,job['reference'],'reference')
                    except Exception as e:
                        with self.lock:job['reference_status']='failed';job['status']='failed';job['error']='Reference inference failed: '+str(e);self._save(job)
                        continue
                    with self.lock:job['reference_status']='completed';self._save(job)
                for index,item in enumerate(job['items']):
                    with self.lock:
                        if job['cancel_requested'] or self.stopping.is_set():break
                        if item['status']=='completed':continue
                        item['status']='running';self._save(job)
                    try:
                        self._run_record(job,item['record'],f'{index:06d}')
                        with self.lock:item['status']='completed';item['error']=None
                    except Exception as e:
                        with self.lock:item['status']='failed';item['error']=str(e)
                    with self.lock:self._save(job)
                with self.lock:
                    done=sum(i['status']=='completed' for i in job['items'])
                    job['status']='cancelled' if job['cancel_requested'] else 'interrupted' if self.stopping.is_set() else 'completed' if done==len(job['items']) else 'partial' if done else 'failed'
                    job['finished_at']=time.time();job['provenance']=dict(self.engine.provenance);self._save(job)
            except Exception as e:
                with self.lock:
                    if name in self.jobs:self.jobs[name]['status']='failed';self.jobs[name]['error']=str(e);self._save(self.jobs[name])
            finally:self.pending.task_done()
    def item(self,name,index):
        job=self.get(name)
        if index=='reference':
            if job.get('reference_status')!='completed':raise ValueError('Reference result is not ready')
            key='reference'
        else:
            if not isinstance(index,int) or not 0<=index<len(job['items']):raise ValueError('Invalid record index')
            if job['items'][index]['status']!='completed':raise ValueError('Record result is not ready')
            key=f'{index:06d}'
        return json.loads((self._dir(name)/'items'/key/'result.json').read_text(encoding='utf8'))
    def export(self,name):
        import pyarrow as pa
        import pyarrow.parquet as pq
        # Snapshot immutable completed items; active jobs may continue after this snapshot.
        with self.lock:job=self.get(name)
        base=self._dir(name);rows=[];positions=[];arrays={};dbn=[];bpseq={};keys={}
        exported=[]
        if job.get('reference_status')=='completed':exported.append(('reference','reference',job['reference'],self.item(name,'reference'),'reference'))
        for index,item in enumerate(job['items']):
            if item['status']=='completed':exported.append((f'item{index:06d}',f'{index:06d}',self.item(name,index)['record'],self.item(name,index),'variant' if job.get('reference') else 'input'))
        for prefix,key,record,result,role in exported:
            row={'id':record['id'],'record_role':role,'sequence':record['sequence'],'length_nt':record['length_nt'],'gc_fraction':record['gc_fraction'],'cca_mode':record['cca_mode'],'sequence_sha256':record['sequence_sha256']}
            row.update({'meta_'+str(k):str(v) for k,v in record.get('metadata',{}).items()})
            for k,v in result.get('thermodynamics',{}).items():
                if isinstance(v,(int,float,bool,str)) or v is None:row['vienna_'+k]=v
            for backend,structure in result.get('structures',{}).items():
                dbn.extend(['>'+record['id']+'|'+backend+'|'+role,record['sequence'],structure['dot_bracket']])
                pairing={i:j for i,j in structure['pairs']};pairing.update({j:i for i,j in structure['pairs']})
                bpseq[f'structures/{prefix}_{backend}.bpseq']='\n'.join(f'{i} {b} {pairing.get(i,0)}' for i,b in enumerate(record['sequence'],1))+'\n'
                for field in ['pair_count','paired_fraction','canonical_pair_count','gu_pair_count','other_pair_count']:row[backend+'_'+field]=structure[field]
                for region,value in structure.get('stem_pairs_by_region',{}).items():row[backend+'_'+region+'_pairs']=value
            comparison=result.get('reference_comparison')
            if comparison:
                row['mutation_count']=comparison['mutation_count'];row['alignment_ambiguous']=comparison['alignment_ambiguous']
                row.update(comparison['embedding_difference']|{'per_nucleotide':None});row.pop('per_nucleotide',None)
                for backend,change in comparison['structure_differences'].items():row[backend+'_delta_pair_distance']=change['base_pair_distance']
            with np.load(base/'items'/key/'embeddings.npz',allow_pickle=False) as features:
                keys[prefix]={'id':record['id'],'record_role':role,'arrays':list(features.files)}
                for feature in features.files:arrays[prefix+'_'+feature]=features[feature]
                for feature in ['cls','mean']:
                    if feature in features:
                        row.update({f'{feature}_{i:03d}':float(value) for i,value in enumerate(features[feature])})
            rows.append(row)
            positions.extend({'id':record['id'],'record_role':role,**p} for p in record['position_map'])
        if not rows:raise ValueError('No completed records to export')
        fields=list(dict.fromkeys(k for row in rows for k in row))
        def csv_bytes(data,columns):
            out=io.StringIO(newline='');writer=csv.DictWriter(out,columns,extrasaction='ignore');writer.writeheader()
            for row in data:
                writer.writerow({k:("'"+v if isinstance(v,str) and v.startswith(('=','+','-','@')) else v) for k,v in row.items()})
            return out.getvalue().encode('utf-8-sig')
        payload={'features.csv':csv_bytes(rows,fields),'position_map.csv':csv_bytes(positions,['id','record_role','sequence_index','position_label','region']),'structures.dbn':('\n'.join(dbn)+'\n').encode()}
        arraybuf=io.BytesIO();np.savez_compressed(arraybuf,**arrays);payload['embeddings.npz']=arraybuf.getvalue()
        arrow=io.BytesIO();pq.write_table(pa.Table.from_pylist([{field:row.get(field) for field in fields} for row in rows]),arrow);payload['features.parquet']=arrow.getvalue()
        payload.update({k:v.encode() for k,v in bpseq.items()})
        # Preserve full JSON reports, including alignment, per-position deltas and SVG views.
        for prefix,key,record,result,role in exported:
            payload[f'reports/{prefix}.json']=(base/'items'/key/'result.json').read_bytes()
        manifest={'schema_version':1,'job':job,'completed_records':sum(i['status']=='completed' for i in job['items']),'exported_records':len(rows),'reference_exported':job.get('reference_status')=='completed','embedding_keys':keys,'provenance':job.get('provenance',dict(self.engine.provenance)),'matrix_semantics':'similarity = nucleotide embedding inner product; not base-pair probability','coordinate_system':'1-based inference sequence; display-only CCA is excluded from embeddings','files':{k:hashlib.sha256(v).hexdigest() for k,v in payload.items()}}
        payload['manifest.json']=json.dumps(manifest,ensure_ascii=False,allow_nan=False,indent=2).encode()
        destination=base/('export-'+uuid.uuid4().hex+'.zip')
        with zipfile.ZipFile(destination,'w',zipfile.ZIP_DEFLATED) as z:
            for filename,value in payload.items():z.writestr(filename,value)
        return destination
    def wait_idle(self,timeout=30):
        deadline=time.monotonic()+timeout
        while self.pending.unfinished_tasks:
            if time.monotonic()>deadline:raise TimeoutError('Jobs did not become idle')
            time.sleep(.02)
    def close(self):
        self.stopping.set();self.thread.join(timeout=15)

