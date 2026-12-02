"""Local, explicitly registered 72nt pilot structures and owned folding lifecycle."""
from __future__ import annotations
import hashlib,json,math,os,re,signal,subprocess,threading,time,uuid,shutil
from contextlib import contextmanager
from pathlib import Path
from trna_queue import TertiaryQueue

def digest(raw):return hashlib.sha256(raw).hexdigest()
LEGACY='legacy_no_explicit_improper'
GUARDED='canonical_improper_v1'
BACKBONE='canonical_backbone_v2'
NATIVE='native_zfold_v1'

def model_identity(sequence,method,stem_evidence=None):
    suffix='_native1' if method==NATIVE else '_stereo1' if method==GUARDED else ''
    if method==BACKBONE:
        from trna_backbone import validate_stems
        stems=(stem_evidence or {}).get('stems',[]);validate_stems(stems,len(sequence))
        if not stems:raise ValueError('骨架/旋向重算需要至少一段有二级结构支持的茎区。')
        template=(stem_evidence or {}).get('template_pdb_sha256','')
        if not re.fullmatch('[0-9a-f]{64}',template):raise ValueError('模板辅助重算需要已核对哈希的亲本模型。')
        profile={'stems':stems,'template_pdb_sha256':template,'protocol':'template_refine_v2_2'}
        suffix='_backbone2_'+digest(json.dumps(profile,sort_keys=True,separators=(',',':')).encode())[:8]
    return 'seq_'+digest(sequence.encode())[:16]+suffix
def mature_input(raw):
    if not isinstance(raw,str) or len(raw)>256:raise ValueError('请输入69nt前体，或末端含CCA的72nt成熟序列。')
    seq=''.join(raw.split()).upper().replace('T','U')
    if not re.fullmatch('[ACGU]+',seq):raise ValueError('三维输入只支持未修饰A/C/G/U或DNA中的T。')
    if len(seq)==69:return seq,seq+'CCA'
    if len(seq)==72 and seq.endswith('CCA'):return seq,seq
    raise ValueError('当前三维流程支持69nt前体，或末端含CCA的72nt成熟序列。')
def atomic_json(path,value):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    temp=path.with_name(path.name+'.'+uuid.uuid4().hex+'.tmp')
    temp.write_text(json.dumps(value,indent=2)+'\n');os.replace(temp,path)

@contextmanager
def registration_lock(root):
    # Kernel releases this lease on service exit, including an unexpected crash.
    with (root/'registration.lock').open('a+b') as stream:
        if os.name=='posix':
            import fcntl
            try:fcntl.flock(stream,fcntl.LOCK_EX|fcntl.LOCK_NB)
            except BlockingIOError:raise RuntimeError('正在登记另一条序列，请稍后重试。')
        try:yield
        finally:
            if os.name=='posix':fcntl.flock(stream,fcntl.LOCK_UN)

def validate_pdb(raw,sequence):
    if not 0<len(raw)<=2_000_000:raise ValueError('PDB size invalid')
    residues={};c4=set();count=0;atoms={}
    for line in raw.decode('ascii').splitlines():
        if not line.startswith('ATOM  '):continue
        if len(line)<54:raise ValueError('Truncated PDB atom')
        chain=line[21].strip();number=int(line[22:26]);code=line[26].strip()
        key=(chain,number,code);base=line[17:20].strip()
        if base not in 'ACGU' or len(base)!=1:raise ValueError('Non-canonical RNA residue')
        if key in residues and residues[key]!=base:raise ValueError('Conflicting residue names')
        residues[key]=base
        xyz=[float(line[a:b]) for a,b in [(30,38),(38,46),(46,54)]]
        if not all(math.isfinite(x) for x in xyz):raise ValueError('Non-finite PDB coordinates')
        atoms.setdefault(key,{})[line[12:16].strip()]=xyz
        if line[12:16].strip()=="C4'":
            if key in c4:raise ValueError('Duplicate RNA backbone atom')
            c4.add(key)
        count+=1
    if ''.join(residues.values())!=sequence or len(c4)!=len(sequence):raise ValueError('PDB mature sequence/backbone mismatch')
    # Fixed-order signed volumes for canonical D-RNA, independently checked against
    # RNA_HelixAssembler templates. These are not CIP R/S labels or a full validation.
    outliers=[];missing=[];checked=0
    centres={"C1'":("O4'","C2'",'BASE',1),"C2'":("C1'","C3'","O2'",-1),
             "C3'":("C2'","C4'","O3'",-1),"C4'":("O4'","C3'","C5'",-1)}
    for i,(key,base) in enumerate(residues.items(),1):
        points=atoms[key]
        for centre,definition in centres.items():
            names=[('N9' if base in 'AG' else 'N1') if a=='BASE' else a for a in definition[:3]]
            if any(a not in points for a in [centre]+names):missing.append({'position':i,'centre':centre});continue
            vectors=[[points[a][j]-points[centre][j] for j in range(3)] for a in names]
            a,b,c=vectors
            volume=a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
            checked+=1
            if volume*definition[3]<=0 or abs(volume)<.25:
                outliers.append({'position':i,'base':base,'centre':centre,'signed_volume':round(volume,5),'issue':'near_planar' if abs(volume)<.25 else 'inverted'})
    quality={'state':'failed' if outliers else 'incomplete' if missing else 'passed_sugar_check',
             'scope':'sugar chirality screening only; excludes clash, bond-angle, pucker and overall fold validation',
             'checked_centres':checked,'outliers':outliers,'missing_centres':missing}
    return {'atom_count':count,'geometry_quality':quality,'usable_for_structure_features':False,
        'residue_map':[{'sequence_index':i,'auth_seq_id':key[1],
        'auth_asym_id':key[0],'insertion_code':key[2]} for i,key in enumerate(residues,1)]}

class TertiaryStore:
    def __init__(self,config=None):
        self.config=config or {};self.enabled=bool(self.config.get('pilot_manifest'))
        self.lock=threading.RLock();self.closed=False;self.scheduler=None
        self.status={};self.records={}
        if not self.enabled:return
        self.manifest=Path(self.config['pilot_manifest']);self.root=self.manifest.parent
        self.pilot=json.loads(self.manifest.read_text(encoding='utf8'))
        if self._generation_method() not in [LEGACY,GUARDED,BACKBONE,NATIVE]:raise ValueError('Unsupported stereochemistry method')
        if self.pilot.get('max_parallel')!=1 or not 0<self.pilot.get('fold_timeout_seconds',0)<=2400:raise ValueError('Unsupported pilot resource limits')
        for record in self.pilot['records']:
            name=record['id'];seq=record['sequence']
            if not re.fullmatch('[A-Za-z0-9_-]+',name) or name in self.records:raise ValueError('Invalid pilot ID')
            if not re.fullmatch('[ACGU]{69}CCA',seq):raise ValueError('Pilot requires mature72ntCCA')
            self.records[name]=record
        if not 1<=len(self.records)<=5:raise ValueError('Pilot record limit exceeded')
        self.state_root=Path(self.config['state_root']);self.state_root.mkdir(parents=True,exist_ok=True)
        self.state_file=self.state_root/'status.json'
        self.dynamic_file=self.state_root/'sequences.json';self.dynamic={};self._load_dynamic()
        self._reload_status()
        self.scheduler=TertiaryQueue(self)
        self.scheduler.start()
    @property
    def active(self):return next(iter(self.scheduler.workers),None) if self.scheduler else None
    @property
    def thread(self):return self.scheduler.workers.get(self.active,{}).get('thread') if self.scheduler else None
    @property
    def process(self):return self.scheduler.workers.get(self.active,{}).get('process') if self.scheduler else None
    def _reload_status(self):
        if self.state_file.exists():self.status=json.loads(self.state_file.read_text())
    def _recover_queue(self):
        live=self._live_stage_names()|set(self.scheduler.workers if self.scheduler else []);changed=False
        for name,value in self.status.items():
            if name not in self.records:continue
            if value.get('status') in ['queued','running','cancelling'] and name not in live:
                try:
                    if (self._folder(name)/'fold-audit.json').exists():self._pdb(name);status='completed'
                    else:status='cancelled' if value.get('cancel_requested') else 'queued'
                    value.update(status=status,error=None)
                except Exception as e:value.update(status='invalid',error=str(e))
                changed=True
        if changed:self._save()
    def _live_stage_names(self):
        live=set();legacy=self._live_pilot()
        if legacy:live.add(legacy)
        for lock in self.state_root.glob('locks/*.lock'):
            try:
                pid=int(lock.read_text());os.kill(pid,0)
                args=Path('/proc',str(pid),'cmdline').read_bytes().decode().split('\0')
                name=args[args.index('--record')+1]
                if name in self.records and self.config['runner'] in args and any(x in args for x in [str(self._manifest_for(name)),str(self._manifest_for(name).with_name('queue-fold-'+name+'.json'))]):live.add(name)
            except (OSError,ValueError,IndexError):pass
        return live
    def _live_pilot(self):
        try:
            pid=int((self.root/'pilot.lock').read_text());os.kill(pid,0)
            args=Path('/proc',str(pid),'cmdline').read_bytes().decode().split('\0')
            name=args[args.index('--record')+1]
            if name not in self.records:return None
            if self.config['runner'] not in args or str(self._manifest_for(name)) not in args:return None
            return name
        except (OSError,ValueError,IndexError):return None
    def _save(self):
        atomic_json(self.state_file,self.status)
    def _load_dynamic(self):
        if not self.dynamic_file.exists():return
        records=json.loads(self.dynamic_file.read_text())
        if not isinstance(records,list) or len(records)>512:raise ValueError('Invalid generated sequence registry')
        for r in records:
            method=r.get('stereochemistry_guard',LEGACY)
            if method not in [LEGACY,GUARDED,BACKBONE,NATIVE]:raise ValueError('Unsupported generated structure method')
            _,seq=mature_input(r['sequence']);name=model_identity(seq,method,r.get('stem_evidence'))
            if r['id']!=name:raise ValueError('Generated sequence identity mismatch')
            self.dynamic[name]=r;self.records[name]=r
    def _manifest_for(self,name):
        return self.state_root/'jobs'/name/'pilot.json' if name in self.dynamic else self.manifest
    def _folder(self,name):return self._manifest_for(name).parent/name
    def _generation_method(self):return self.config.get('stereochemistry_guard',self.pilot.get('stereochemistry_guard',LEGACY))
    def _recover_stale_lock(self):
        if os.name!='posix':return
        lock=self.root/'pilot.lock'
        try:
            before=lock.stat();raw=lock.read_bytes();pid=int(raw)
            if pid<=0:return
            try:os.kill(pid,0)
            except ProcessLookupError:
                after=lock.stat()
                if (before.st_ino,before.st_mtime_ns,before.st_ctime_ns)==(after.st_ino,after.st_mtime_ns,after.st_ctime_ns) and lock.read_bytes()==raw:lock.unlink()
        except (OSError,ValueError):return
    def generate(self,body):
        with self.lock:
            if not self.enabled or self.closed:raise RuntimeError('三级结构服务未就绪。')
            self.scheduler.require_owner()
            with registration_lock(self.state_root):return self._generate(body)
    def _generate(self,body):
            if set(body)-{'id','sequence','reference_sequence','stem_evidence'}:raise ValueError('Unknown generation request field')
            raw,seq=mature_input(body.get('sequence'))
            title=body.get('id','当前序列')
            if not isinstance(title,str) or not 1<=len(title)<=100:raise ValueError('Sequence name must be1–100characters')
            ref=mature_input(body['reference_sequence'])[1] if body.get('reference_sequence') else None
            self._load_dynamic()
            method=self._generation_method()
            evidence=None
            if method in [BACKBONE,NATIVE]:
                evidence=body.get('stem_evidence')
                if evidence is None:
                    provider=getattr(self,'secondary_provider',None)
                    if not provider:raise ValueError('请先完成二级结构分析，再生成骨架/旋向约束模型。')
                    evidence=provider(seq)
                else:
                    verifier=getattr(self,'secondary_validator',None)
                    if not verifier:raise ValueError('缺少二级结果核对接口，不能接受外部茎区声明。')
                    evidence=verifier(seq,evidence)
                if not isinstance(evidence,dict) or not re.fullmatch('[0-9a-f]{64}',evidence.get('source_sha256','')):raise ValueError('Invalid secondary stem evidence')
                from trna_backbone import WC
                for stem in evidence.get('stems',[]):
                    for a,b in stem:
                        if not 1<=a<b<=len(seq) or seq[a-1]+seq[b-1] not in WC:raise ValueError('Stem sequence/pair mismatch')
            name=model_identity(seq,method,evidence)
            existing=self.records.get(name) if method==BACKBONE else next((r for r in self.records.values() if r['sequence']==seq and self._entry(r['id'])['structure_method']==method),None)
            if existing:
                entry=self._entry(existing['id'])
                return entry if entry['status'] in ['completed','queued','running','cancelling'] else self.start(existing['id'])
            if len(self.dynamic)>=512:raise ValueError('本地三维序列登记上限为512条。')
            record={'id':name,'display_name':title,'input_sequence':raw,'sequence':seq,'reference_sequence':ref,
                'sequence_sha256':digest(seq.encode()),'processing':'appendCCAto69nt; preserve72ntmatureCCA','stereochemistry_guard':method}
            if evidence:
                record['stem_evidence']=evidence
            if evidence and method==BACKBONE:
                provider=getattr(self,'template_provider',None)
                if not provider:raise ValueError('缺少已验证的亲本模板接口。')
                record['template']=provider(seq,evidence)
            folder=self.state_root/'jobs'/name;folder.mkdir(parents=True,exist_ok=True)
            pilot={**self.pilot,'records':[record],'resource_lock':str(self.root/'pilot.lock'),'stereochemistry_guard':method}
            if method in [BACKBONE,NATIVE]:
                pilot['fold_timeout_seconds']=2400
                target=folder/name;target.mkdir(parents=True,exist_ok=True)
                for previous in list(self.records.values()):
                    if previous['sequence']!=seq:continue
                    try:
                        _,geometry=self._geometry(previous['id'])
                        if geometry.get('source_commit')!=self.pilot.get('source_commit'):continue
                        for file in ['geometry.npz','geometry-audit.json']:shutil.copy2(self._folder(previous['id'])/file,target/file)
                        record['geometry_source_id']=previous['id'];break
                    except (OSError,ValueError,KeyError):continue
            atomic_json(folder/'pilot.json',pilot)
            for suffix in ['fasta','a3m']:(folder/(name+'.'+suffix)).write_text('>'+name+'\n'+seq+'\n')
            self.dynamic[name]=record;self.records[name]=record
            atomic_json(self.dynamic_file,list(self.dynamic.values()))
            return self.start(name)
    def _record(self,name):
        if name not in self.records:raise KeyError('Unknown tertiary sample')
        return self.records[name]
    def _geometry(self,name):
        record=self._record(name);folder=self._folder(name)
        audit=json.loads((folder/'geometry-audit.json').read_text())
        if audit['sequence']!=record['sequence']:raise ValueError('Geometry sequence mismatch')
        raw=(folder/'geometry.npz').read_bytes()
        if digest(raw)!=audit['geometry_sha256']:raise ValueError('Geometry hash mismatch')
        return raw,audit
    def _pdb(self,name):
        # Reuse verified bytes only while every provenance input is unchanged.
        folder=self._folder(name);record=self._record(name)
        paths=[folder/file for file in ['model_1.pdb','fold-audit.json','geometry-audit.json','backbone-qc.json']]
        def stamp(path):
            # DrvFS metadata can lag behind Windows writes; content hashes keep
            # same-size edits detectable without repeating the geometry parser.
            try:return digest(path.read_bytes())
            except FileNotFoundError:return None
        key=(json.dumps(record,sort_keys=True),tuple(stamp(p) for p in paths))
        cache=getattr(self,'_pdb_cache',None)
        if cache is None:self._pdb_cache=cache={}
        if name in cache and cache[name][0]==key:return cache[name][1]
        cache.pop(name,None)
        result=self._read_pdb(name)
        # Do not cache a read overlapping a writer.
        if key[1]==tuple(stamp(p) for p in paths):
            if len(cache)>=128:cache.pop(next(iter(cache)))
            cache[name]=(key,result)
        return result
    def _read_pdb(self,name):
        record=self._record(name);folder=self._folder(name)
        if not (folder/'fold-audit.json').exists():return self._candidate_pdb(name)
        audit=json.loads((folder/'fold-audit.json').read_text());raw=(folder/'model_1.pdb').read_bytes()
        if audit['sequence']!=record['sequence'] or audit['residues']!=72 or not audit['finite_coordinates']:raise ValueError('Fold audit mismatch')
        if digest(raw)!=audit['pdb_sha256']:raise ValueError('PDB hash mismatch')
        geom=json.loads((folder/'geometry-audit.json').read_text())
        if geom['sequence']!=record['sequence'] or geom['geometry_sha256']!=audit['geometry_sha256']:raise ValueError('Fold/geometry provenance mismatch')
        mapping=validate_pdb(raw,record['sequence'])
        declared=record.get('stereochemistry_guard',LEGACY) if name in self.dynamic else self.pilot.get('stereochemistry_guard',LEGACY)
        if declared in [GUARDED,BACKBONE,NATIVE] and audit.get('stereochemistry_guard')!=declared:raise ValueError('Structure method provenance mismatch')
        if audit.get('stereochemistry_guard') in [GUARDED,BACKBONE] and mapping['geometry_quality']['state']!='passed_sugar_check':raise ValueError('Guarded structure failed sugar stereochemistry')
        if declared==BACKBONE:
            from trna_backbone import parse_atoms
            from trna_heavy_atoms import missing_heavy_atoms
            if missing_heavy_atoms(parse_atoms(raw)):raise ValueError('骨架质检失败：缺少规范 RNA 重原子。')
        qc_hash=audit.get('backbone_qc_sha256') if declared in [BACKBONE,NATIVE] else record.get('expanded_qc_sha256')
        if declared==BACKBONE and not qc_hash:raise ValueError('缺少骨架/旋向质检记录。')
        if declared==NATIVE and not qc_hash:raise ValueError('缺少原版折叠的诊断质检记录。')
        if declared==BACKBONE and (audit.get('generation_protocol')!='template_refine_v2_2' or audit.get('template_pdb_sha256')!=record.get('stem_evidence',{}).get('template_pdb_sha256')):raise ValueError('Template protocol provenance mismatch')
        if qc_hash:
            qc_raw=(folder/'backbone-qc.json').read_bytes();qc=json.loads(qc_raw)
            if digest(qc_raw)!=qc_hash or qc.get('pdb_sha256')!=digest(raw) or qc.get('policy')!='rna_backbone_helix_v2':raise ValueError('Backbone QC provenance mismatch')
            if declared==BACKBONE and qc.get('stem_evidence')!=record.get('stem_evidence'):raise ValueError('Backbone stem evidence mismatch')
            if not qc.get('passed') and declared!=NATIVE:raise ValueError('骨架或螺旋旋向质检未通过；历史模型保留，需重算。')
            self._attach_quality(mapping,qc)
        return raw,audit,mapping
    @staticmethod
    def _attach_quality(mapping,qc):
        positions=set(p['position'] for key in ['backbone_angle_outliers','base_planarity_outliers'] for p in qc.get(key,[]))
        for p in qc.get('backbone_bond_outliers',[]):positions.update(p.get('positions',[]))
        for p in qc.get('severe_heavy_contacts',[]):
            positions.update(a[0] for a in p.get('atoms',[]) if a and isinstance(a[0],int))
            for key in ['position','position1','position2']:
                if isinstance(p.get(key),int):positions.add(p[key])
        positions.update(p['position'] for p in qc.get('missing_atoms_or_breaks',[]) if isinstance(p.get('position'),int))
        for helix in qc.get('helices',[]):
            if not helix.get('right_handed'):positions.update(i for pair in helix.get('pairs',[]) for i in pair)
        mapping['quality_positions']=sorted(positions|{p['position'] for p in mapping['geometry_quality']['outliers']})
        mapping['backbone_quality']={'state':qc['state'],'policy':qc['policy'],'passed':qc['passed'],'helices':[{'mean_twist_deg':h['mean_twist_deg'],'right_handed':h['right_handed']} for h in qc['helices']],
            'counts':{k:len(qc.get(k,[])) for k in ['missing_atoms_or_breaks','backbone_bond_outliers','backbone_angle_outliers','base_planarity_outliers','severe_heavy_contacts']}}
    def _candidate_pdb(self,name):
        record=self._record(name);folder=self._folder(name)
        raw=(folder/'model_1.pdb').read_bytes();qc=json.loads((folder/'backbone-qc.json').read_text())
        if qc.get('pdb_sha256')!=digest(raw) or qc.get('policy')!='rna_backbone_helix_v2':raise ValueError('Candidate QC/PDB provenance mismatch')
        _,geometry=self._geometry(name)
        if record.get('stereochemistry_guard')==BACKBONE and qc.get('stem_evidence')!=record.get('stem_evidence'):raise ValueError('Candidate stem provenance mismatch')
        mapping=validate_pdb(raw,record['sequence']);self._attach_quality(mapping,qc)
        return raw,{'candidate_only':True,'sequence':record['sequence'],'pdb_sha256':digest(raw),'geometry_sha256':geometry['geometry_sha256']},mapping
    def _quality_failure(self,name):
        try:qc=json.loads((self._folder(name)/'backbone-qc.json').read_text())
        except (OSError,ValueError):return None
        if qc.get('passed') is not False:return None
        labels=[('missing_atoms_or_breaks','缺原子/断链'),('backbone_bond_outliers','键长'),('backbone_angle_outliers','键角'),('base_planarity_outliers','碱基平面'),('severe_heavy_contacts','严重碰撞')]
        parts=[label+' '+str(len(qc.get(key,[])))+' 项' for key,label in labels if qc.get(key)]
        left=sum(not h.get('right_handed',False) for h in qc.get('helices',[]))
        if left:parts.append('螺旋旋向 '+str(left)+' 项')
        return '结构质检未通过：'+('；'.join(parts) or '请查看质检报告')+'。候选模型与报告已保留。'
    def _entry(self,name,live_names=None):
        record=self._record(name);folder=self._folder(name);seq=record['sequence']
        parent=record.get('reference_sequence') if name in self.dynamic else next(iter(self.records.values()))['sequence']
        value={'id':name,'display_name':record.get('display_name',name),'sequence':seq,'length_nt':72,'source_length_nt':len(record.get('input_sequence',record.get('input_69nt',seq))),
            'structure_method':record.get('stereochemistry_guard',LEGACY) if name in self.dynamic else self.pilot.get('stereochemistry_guard',LEGACY),
            'condition':'query_only_no_evolutionary_homologs','decoys':1,'accuracy_validated':False,
            'library_positions':[] if name in self.dynamic else list(range(28,37)),'cca_positions':[70,71,72],
            'mutation_positions':[i+1 for i,(a,b) in enumerate(zip(parent,seq)) if a!=b] if parent else [],
            'status':'geometry_ready' if (folder/'geometry-audit.json').exists() else 'not_started' if name in self.dynamic else 'unavailable',
            'geometry_available':(folder/'geometry.npz').exists()}
        value.update(self.status.get(name,{}))
        if record.get('stereochemistry_guard')==BACKBONE:
            template=record.get('template',{});origin=self.records.get(template.get('id'),{})
            value.update(generation_protocol='template_refine_v2_2',template_assisted=True,template={
                'id':template.get('id'),'display_name':origin.get('display_name',template.get('id')),'pdb_sha256':template.get('pdb_sha256'),
                'role':'analysis_reference','source':'共用分析参考模板，可能跨支架；不是独立从零预测，也不表示生物学亲本关系'})
        try:
            if (folder/'fold-audit.json').exists():
                raw,audit,mapping=self._pdb(name)
                value.update(status='completed',pdb_sha256=digest(raw),fold_seconds=audit.get('elapsed_seconds'),
                    residue_map=mapping['residue_map'],atom_count=mapping['atom_count'],
                    geometry_quality=mapping['geometry_quality'],usable_for_structure_features=mapping['usable_for_structure_features'],error=None)
                value['backbone_quality']=mapping.get('backbone_quality',{'state':'unchecked','passed':False})
                value['quality_positions']=mapping.get('quality_positions',[])
                value['structure_method']=audit.get('stereochemistry_guard',LEGACY)
            elif (folder/'model_1.pdb').exists():
                if value['status'] not in ['failed','cancelled','interrupted']:value['status']='interrupted'
                if not value.get('error'):value['error']='上次结构输出尚未完成校验；可重试折叠。'
                if value['status']=='failed':value['error']=self._quality_failure(name) or value.get('error')
                if (folder/'backbone-qc.json').exists():
                    raw,_,mapping=self._pdb(name)
                    value.update(mapping,status='candidate',pdb_sha256=digest(raw),quality_warning=True,error=self._quality_failure(name) or '未完成最终审计的候选结构；仅供检查。')
        except Exception as e:value.update(status='invalid',error=str(e))
        value['confidence']={'plddt':None,'pae':None,'source':'not_provided_by_deployed_zfold','label':'当前模型未提供 pLDDT / PAE'}
        if value.get('quality_positions') or value.get('geometry_quality',{}).get('state')=='failed':value['quality_warning']=True
        value['can_cancel']=bool(self.scheduler and self.scheduler.owner and (value['status']=='queued' or name in self.scheduler.workers))
        if self.scheduler and name in self.scheduler.workers or name in (self._live_stage_names() if live_names is None else live_names):
            running=self.status.get(name,{})
            value['status']='cancelling' if running.get('cancel_requested') else 'running'
            value['phase']=self.status.get(name,{}).get('phase') or ('fold' if (folder/'geometry-audit.json').exists() else 'geometry')
            if running.get('started_at'):value['elapsed_seconds']=time.time()-running['started_at']
        return value
    def catalog(self):
        with self.lock:
            if self.enabled:self._load_dynamic()
            if self.enabled and not self.scheduler.owner:self._reload_status()
            live=self._live_stage_names() if self.enabled else set()
            return {'enabled':self.enabled,'generation_method':self._generation_method() if self.enabled else None,
                    'active_id':self.active or (self._live_pilot() if self.enabled else None),
                    'queue':self.scheduler.summary() if self.enabled else None,'records':[self._entry(n,live) for n in self.records]}
    def pdb(self,name):
        with self.lock:return self._pdb(name)[0]
    def geometry(self,name):
        with self.lock:return self._geometry(name)[0]
    def quality(self,name):
        with self.lock:
            record=self._record(name);folder=self._folder(name)
            if not (folder/'fold-audit.json').exists():
                self._candidate_pdb(name)
                return (folder/'backbone-qc.json').read_bytes()
            audit=json.loads((folder/'fold-audit.json').read_text())
            expected=audit.get('backbone_qc_sha256') if audit.get('stereochemistry_guard') in [BACKBONE,NATIVE] else record.get('expanded_qc_sha256')
            if not expected:raise ValueError('该版本尚无骨架/旋向质检记录。')
            raw=(folder/'backbone-qc.json').read_bytes();value=json.loads(raw)
            if digest(raw)!=expected or value.get('pdb_sha256')!=digest((folder/'model_1.pdb').read_bytes()):raise ValueError('Backbone QC provenance mismatch')
            return raw
    def start(self,name):
        with self.lock:
            self._record(name)
            self.scheduler.require_owner()
            entry=self._entry(name)
            if entry['status']=='completed':raise ValueError('该结构已完成，可直接查看或下载。')
            if entry['status'] in ['queued','running','cancelling']:return entry
            if entry['structure_method']!=self._generation_method():raise ValueError('请点击上方生成按钮，以当前手性约束方法重新生成；原始结果保留。')
            if entry['status']=='invalid':raise ValueError('结构文件校验失败，请检查本地试点结果。')
            if (self._folder(name)/'geometry-audit.json').exists():self._geometry(name)
            elif name not in self.dynamic:raise ValueError('该试点尚未完成几何预测。')
            self.status[name]={'status':'queued','queued_at':time.time(),'started_at':None,'error':None,'paused':False}
            self._save();self.scheduler.wake.set()
            return self._entry(name)
    def _execute_stage(self,name,stage):
        manifest=self._manifest_for(name)
        # Each launcher is still serial. Only CPU folds use independent locks;
        # all geometry workers retain the original shared GPU lock.
        lock=self.root/'pilot.lock' if stage=='geometry' else self.state_root/'locks'/(name+'.fold.lock')
        lock.parent.mkdir(parents=True,exist_ok=True)
        if stage=='fold' and lock.exists():
            try:
                pid=int(lock.read_text())
                try:os.kill(pid,0)
                except ProcessLookupError:lock.unlink()
            except (OSError,ValueError):pass
        run_manifest=manifest
        if stage=='fold':
            payload=json.loads(manifest.read_text());payload['resource_lock']=str(lock)
            run_manifest=manifest.with_name('queue-fold-'+name+'.json');atomic_json(run_manifest,payload)
        env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',TMPDIR=self.pilot['external_temp_root'])
        with (self.state_root/(name+'-'+stage+'-launcher.log')).open('w') as log:
            with self.lock:
                worker=self.scheduler.workers[name]
                if self.closed or self.status[name].get('cancel_requested'):raise RuntimeError('三维任务已取消。')
                proc=subprocess.Popen([self.pilot['python'],'-u','-B',self.config['runner'],str(run_manifest),'--record',name,'--stage',stage],stdout=log,stderr=subprocess.STDOUT,env=env,start_new_session=True)
                worker['process']=proc
            stage_timeout=json.loads(run_manifest.read_text())[stage+'_timeout_seconds']
            try:code=proc.wait(timeout=(stage_timeout+60))
            except subprocess.TimeoutExpired:self._terminate_process(proc);raise RuntimeError('三维任务超过运行上限。')
        if code!=0:raise RuntimeError(self._quality_failure(name) if stage=='fold' and self._quality_failure(name) else stage+' 未完成；计算日志已保存，可重试。')
    def _terminate_process(self,proc):
        if proc and proc.poll() is None:
            try:os.killpg(proc.pid,signal.SIGTERM)
            except ProcessLookupError:return
            try:proc.wait(timeout=20)
            except subprocess.TimeoutExpired:os.killpg(proc.pid,signal.SIGKILL);proc.wait()
    def cancel(self,name):
        with self.lock:
            self._record(name)
            self.scheduler.require_owner()
            if self.status.get(name,{}).get('status') not in ['queued','running','cancelling']:raise ValueError('该三维样本当前没有待处理任务。')
            worker=self.scheduler.workers.get(name)
            if not worker and self.status[name]['status'] in ['running','cancelling']:raise RuntimeError('该任务由此前的服务进程运行，请等待当前阶段结束。')
            self.status[name]['cancel_requested']=True;self.status[name]['status']='cancelling' if worker else 'cancelled';self._save()
            if worker and worker.get('process') and worker['process'].poll() is None:
                try:os.killpg(worker['process'].pid,signal.SIGTERM)
                except ProcessLookupError:pass
            return self._entry(name)
    def queue_control(self,names,action):
        if action not in ['status','pause','resume','cancel']:raise ValueError('Unknown queue action')
        with self.lock:
            if action!='status':self.scheduler.require_owner()
            for name in names:
                if name not in self.status:continue
                value=self.status[name]
                if value.get('status') not in ['queued','running','cancelling']:continue
                if action=='cancel':self.cancel(name)
                elif action in ['pause','resume']:value['paused']=action=='pause'
            if action!='status':self._save();self.scheduler.wake.set()
            return self.catalog()
    def close(self):
        with self.lock:self.closed=True
        if self.scheduler:self.scheduler.close()
