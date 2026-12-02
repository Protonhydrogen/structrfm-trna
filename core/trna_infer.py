"""Local structRFM adapter. All structure/energy/feature sources stay separate."""
from __future__ import annotations
import hashlib
import importlib.metadata
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import numpy as np
from trna_core import structure_metrics

class InferenceEngine:
    def __init__(self,config):
        self.config=config;self.models={};self.device=None;self.torch=None
        def _version(name):
            try:return importlib.metadata.version(name)
            except importlib.metadata.PackageNotFoundError:return None
        self.provenance={'adapter_version':'0.2.0','adapter_sha256':{name:hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest() for name in ['trna_infer.py','trna_core.py','trna_jobs.py','trna_vienna.py']},'base_model_sha256':config['base_model_sha256'],'structrfm_commit':config['structrfm_commit'],'folding_commit':config['folding_commit'],'checkpoint_release':'v0.0.8','checkpoint_files':config['checkpoint_files'],'shared_cuda_site':config.get('shared_cuda_site'),'feature_semantics':'CLS and per-nucleotide final-layer hidden states; similarity is their inner product, not pairing probability','packages':{n:_version(n) for n in ['torch','transformers','numpy','structRFM','BPfold']},'python':sys.version.split()[0]}
        for p in [config['fold_interface_dir'],str(Path(config['source_root'])/'tasks'/'seqcls_ssp')]:sys.path.insert(0,p)
        self.checked=set()
    def health(self):
        return {'model_files_present':all(Path(self.config['checkpoint_root'],name).exists() for name in self.config['checkpoint_files']),'loaded_models':list(self.models),'device':self.device,'provenance':self.provenance}
    def _check_file(self,name):
        if name in self.checked:return
        path=Path(self.config['checkpoint_root'])/name
        expected=self.config['checkpoint_files'][name]['sha256']
        with path.open('rb') as f:actual=hashlib.file_digest(f,'sha256').hexdigest()
        if actual!=expected:raise ValueError('Checkpoint SHA-256 mismatch: '+name)
        self.checked.add(name)
    def _prepare(self,requested):
        if self.torch is None:
            import torch
            self.torch=torch;torch.set_num_threads(4)
        torch=self.torch
        if requested=='cuda' and not torch.cuda.is_available():raise RuntimeError('CUDA requested but unavailable; choose CPU explicitly')
        device='cuda:0' if requested!='cpu' and torch.cuda.is_available() else 'cpu'
        if self.device!=device:
            self.models.clear();self.device=device
            if torch.cuda.is_available():torch.cuda.empty_cache()
        self.provenance['device']=device
        self.provenance['gpu']=torch.cuda.get_device_name(0) if device.startswith('cuda') else None
        self.provenance['cuda_build']=torch.version.cuda
        return torch
    def _backbone(self):
        if 'backbone' not in self.models:
            from structRFM.infer import structRFM_infer
            self._check_file('structRFM_checkpoint.tar.gz')
            with (Path(self.config['base_checkpoint'])/'model.safetensors').open('rb') as f:
                if hashlib.file_digest(f,'sha256').hexdigest()!=self.config['base_model_sha256']:raise ValueError('Extracted backbone SHA-256 mismatch')
            self.models['backbone']=structRFM_infer(from_pretrained=self.config['base_checkpoint'],device=self.device)
        return self.models['backbone']
    def _secondary(self,label,sequence):
        torch=self.torch
        if 'ssp_module' not in self.models:
            spec=importlib.util.spec_from_file_location('structrfm_ssp_script',Path(self.config['source_root'])/'scripts'/'structRFM_SSP.py')
            module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module);self.models['ssp_module']=module
        module=self.models['ssp_module'];key='ssp_'+label
        if key not in self.models:
            filename='structRFM_SSP_'+label+'.pt';self._check_file(filename)
            # Same initialization/configuration as the pinned official SSP script,
            # with explicit device placement to keep CPU jobs off the GPU.
            tokenizer=module.get_mlm_tokenizer(max_length=514)
            backbone=module.get_structRFM(from_pretrained=None,output_hidden_states=True,tokenizer=tokenizer,**module.get_model_scale('base'))
            lm=module.structRFMForSsp(backbone)
            settings={'max_helix_length':30,'embed_size':64,'num_filters':(64,)*8,'filter_size':(5,3,5,3,5,3,5,3),'pool_size':(1,),'dilation':0,'num_lstm_layers':2,'num_lstm_units':32,'num_transformer_layers':0,'num_hidden_units':(32,),'num_paired_filters':(64,)*8,'paired_filter_size':(5,3,5,3,5,3,5,3),'dropout_rate':0.5,'fc_dropout_rate':0.5,'num_att':8,'pair_join':'cat','no_split_lr':False,'n_out_paired_layers':3,'n_out_unpaired_layers':0,'exclude_diag':True,'embed_dim':768}
            model=module.MixedFold(init_param=module.param_turner2004,**settings)
            weights=torch.load(Path(self.config['checkpoint_root'])/filename,map_location='cpu',weights_only=True)
            if not {'model','pretrained_model'}<=set(weights):raise ValueError('SSP checkpoint must contain folding and language-model weights')
            model.load_state_dict(weights['model']);lm.load_state_dict(weights['pretrained_model'])
            model=model.to(self.device);lm=lm.to(self.device);model.eval();lm.eval()
            self.models[key]=(model,tokenizer,lm)
        model,tokenizer,lm=self.models[key]
        batch=module.SSP_collator(max_seq_len=512,tokenizer=tokenizer)([{'name':'input','seq':sequence}])
        if batch['seqs'][0]!=sequence:raise ValueError('Upstream SSP attempted truncation')
        tensor=torch.from_numpy(batch['input_ids']).unsqueeze(0).to(self.device)
        with torch.no_grad():
            embedding=lm(tensor,names=['input']);scores,preds,bps=model((sequence,),embedding)
        from BPfold.util.RNA_kit import connects2dbn
        structure=connects2dbn(bps[0][1:])
        structure_metrics(sequence,structure)
        return structure
    def _vienna(self,record,structures):
        helper=Path(__file__).with_name('trna_vienna.py').resolve()
        # Helper runs with the configured interpreter; no host-specific path translation.
        if not helper.is_file():raise RuntimeError('ViennaRNA helper script is missing')
        windows_script=str(helper)
        response=subprocess.run([self.config.get('vienna_python') or sys.executable,'-B',windows_script],input=json.dumps({'sequence':record['sequence'],'display_sequence':record['display_sequence'],'structures':structures}),capture_output=True,text=True,encoding='utf8',timeout=90)
        if response.returncode:raise RuntimeError('ViennaRNA helper failed: '+response.stderr[-1500:])
        return json.loads(response.stdout)
    def analyze(self,record,options):
        start=time.perf_counter();torch=self._prepare(options['device'])
        if self.device.startswith('cuda'):torch.cuda.reset_peak_memory_stats()
        features=self._backbone().extract_feature(record['sequence'])
        seq=features['seq_feat'].detach().float().cpu().numpy()
        if seq.shape!=(record['length_nt'],768):raise ValueError(f'Unexpected sequence embedding shape {seq.shape}; expected {(record["length_nt"],768)}')
        arrays={'cls':features['cls_feat'].detach().float().cpu().numpy(),'mean':seq.mean(axis=0)}
        if options['include_per_nt']:arrays['nucleotide']=seq
        regions={}
        for position in record['position_map']:
            if position['region']!='unassigned':regions.setdefault(position['region'],[]).append(position['sequence_index']-1)
        for region,indices in regions.items():arrays['region_'+region]=seq[indices].mean(axis=0)
        result={'id':record['id'],'sequence':record['sequence'],'length_nt':record['length_nt'],'basic':{'gc_fraction':record['gc_fraction'],'base_counts':record['base_counts']},'structures':{},'embedding_shapes':{'cls':[768],'nucleotide':[len(seq),768]},'region_embedding_names':list(regions),'device':self.device}
        if options['include_similarity']:
            similarity=seq@seq.T;arrays['similarity']=similarity;low=float(similarity.min());high=float(similarity.max())
            preview=np.rint((similarity-low)/(high-low or 1)*255).astype(np.uint8)
            result['similarity_preview']={'label':'Embedding inner-product similarity (not base-pair probability)','min':low,'max':high,'size':len(seq),'values':preview.ravel().tolist()}
        structures={label:self._secondary(label,record['sequence']) for label in options['checkpoints']}
        if options['vienna']:
            vienna=self._vienna(record,structures);structures['vienna_mfe']=vienna.pop('mfe_structure');plots=vienna.pop('plots')
            self.provenance['viennarna']=vienna['version'];result['thermodynamics']=vienna
        else:plots={}
        for label,structure in structures.items():
            metrics=structure_metrics(record['sequence'],structure,record['position_map'])
            result['structures'][label]={**metrics,'dot_bracket':structure,'display_dot_bracket':structure+'.'*(len(record['display_sequence'])-len(structure)),'display_sequence':record['display_sequence'],'source':'ViennaRNA MFE' if label=='vienna_mfe' else 'structRFM SSP '+label,'checkpoint_sha256':None if label=='vienna_mfe' else self.config['checkpoint_files']['structRFM_SSP_'+label+'.pt']['sha256'],'svg':plots.get(label)}
        if self.device.startswith('cuda'):torch.cuda.synchronize()
        result['elapsed_seconds']=time.perf_counter()-start
        result['peak_gpu_memory_mib']=round(torch.cuda.max_memory_allocated()/2**20,2) if self.device.startswith('cuda') else 0
        result['provenance']=dict(self.provenance)
        return result,arrays

