"""Versioned RNA geometry screening, not MolProbity or fold-accuracy validation."""
from __future__ import annotations
import hashlib,json
from collections import Counter
import numpy as np

POLICY='rna_backbone_helix_v2'
WC={'AU','UA','GC','CG','GU','UG'}
LOCAL_BONDS=[("P","O5'",1.60),("O5'","C5'",1.43),("C5'","C4'",1.51),("C4'","C3'",1.52),("C3'","O3'",1.43),
    ("C4'","O4'",1.45),("O4'","C1'",1.43),("C1'","C2'",1.52),("C2'","C3'",1.52),("C2'","O2'",1.43)]
LOCAL_ANGLES=[("P","O5'","C5'",120.),("O5'","C5'","C4'",110.),("C5'","C4'","C3'",115.),("C4'","C3'","O3'",113.)]
RINGS={'A':['N9','C8','N7','C5','C6','N1','C2','N3','C4'],'G':['N9','C8','N7','C5','C6','N1','C2','N3','C4'],
       'C':['N1','C2','N3','C4','C5','C6'],'U':['N1','C2','N3','C4','C5','C6']}

def parse_atoms(raw):
    residues={}
    for line in raw.decode('ascii').splitlines():
        if not line.startswith('ATOM  '):continue
        key=(line[21],int(line[22:26]),line[26]);r=residues.setdefault(key,{'base':line[17:20].strip(),'chain':line[21],'atoms':{}})
        name=line[12:16].strip()
        if name in r['atoms']:raise ValueError('Duplicate PDB atom')
        xyz=np.array([float(line[a:b]) for a,b in [(30,38),(38,46),(46,54)]])
        if not np.isfinite(xyz).all():raise ValueError('Nonfinite PDB coordinate')
        r['atoms'][name]=xyz
    if not residues:raise ValueError('Empty RNA PDB')
    return list(residues.values())

def validate_stems(stems,length):
    if not isinstance(stems,list) or len(stems)>30:raise ValueError('Invalid stem list')
    occupied=set()
    for stem in stems:
        if not isinstance(stem,list) or not 3<=len(stem)<=30:raise ValueError('Supported stems require at least3 consecutive pairs')
        for k,pair in enumerate(stem):
            if not isinstance(pair,(list,tuple)) or len(pair)!=2 or any(type(i)!=int for i in pair) or not 1<=pair[0]<pair[1]<=length:raise ValueError('Invalid stem pair')
            if k and list(pair)!=[stem[k-1][0]+1,stem[k-1][1]-1]:raise ValueError('Nonconsecutive stem')
            if any(i in occupied for i in pair):raise ValueError('Conflicting stem positions')
            occupied.update(pair)
    return stems

def consensus_stems(structures,sequence):
    selected={k:v for k,v in structures.items() if k in ['bpRNA1m','RNAStrAlign','vienna_mfe']}
    votes=Counter()
    for value in selected.values():
        for a,b in set(tuple(sorted(p)) for p in value.get('pairs',[])):
            if 1<=a<b<=len(sequence) and sequence[a-1]+sequence[b-1] in WC:votes[(a,b)]+=1
    pairs={p for p,n in votes.items() if n>=2};stems=[]
    for a,b in sorted(pairs):
        if (a-1,b+1) in pairs:continue
        stem=[]
        while (a,b) in pairs:stem.append([a,b]);a+=1;b-=1
        if len(stem)>=3:stems.append(stem)
    validate_stems(stems,len(sequence))
    frozen={k:v.get('pairs',[]) for k,v in selected.items()}
    return {'stems':stems,'methods':list(selected),'rule':'canonical/GU pairs supported by at least2 methods; consecutive stems>=3bp',
        'source_sha256':hashlib.sha256(json.dumps(frozen,sort_keys=True).encode()).hexdigest(),'experimental':False}

def torsion(p):
    a,b,c,d=p;v=a-b;axis=c-b;size=np.linalg.norm(axis)
    if size<1e-8:raise ValueError('Degenerate torsion')
    axis=axis/size;v=v-np.dot(v,axis)*axis;w=d-c;w=w-np.dot(w,axis)*axis
    if min(np.linalg.norm(v),np.linalg.norm(w))<1e-8:raise ValueError('Degenerate torsion')
    return float(np.degrees(np.arctan2(np.dot(np.cross(axis,v),w),np.dot(v,w))))

def angle(a,b,c):
    x=a-b;y=c-b;den=np.linalg.norm(x)*np.linalg.norm(y)
    if den<1e-8:raise ValueError('Degenerate bond angle')
    return float(np.degrees(np.arccos(np.clip(np.dot(x,y)/den,-1,1))))

def audit_backbone(raw,stems):
    residues=parse_atoms(raw) if isinstance(raw,bytes) else raw;validate_stems(stems,len(residues))
    from trna_heavy_atoms import missing_heavy_atoms
    missing=missing_heavy_atoms(residues);bonds=[];angles=[];torsions=[];planes=[];graph={};points={}
    def bond(i,a,j,b,target):
        if a not in residues[i]['atoms'] or b not in residues[j]['atoms']:return
        x=(i,a);y=(j,b);graph[x].add(y);graph[y].add(x)
        distance=float(np.linalg.norm(points[x]-points[y]))
        if abs(distance-target)>.25:bonds.append({'positions':[i+1,j+1],'atoms':[a,b],'distance_A':distance,'target_A':target})
    for i,r in enumerate(residues):
        for a,xyz in r['atoms'].items():
            if not a.startswith('H'):points[(i,a)]=xyz;graph[(i,a)]=set()
        required={a for a,b,_ in LOCAL_BONDS}|{b for a,b,_ in LOCAL_BONDS}|set(RINGS.get(r['base'],[]))
        missing.extend({'position':i+1,'atom':a} for a in required-r['atoms'].keys())
    for i,r in enumerate(residues):
        atoms=r['atoms']
        for a,b,target in LOCAL_BONDS:bond(i,a,i,b,target)
        for a,b,c,target in LOCAL_ANGLES:
            if all(x in atoms for x in [a,b,c]):
                actual=angle(atoms[a],atoms[b],atoms[c])
                if abs(actual-target)>25:angles.append({'position':i+1,'atoms':[a,b,c],'angle_deg':actual,'target_deg':target})
        base='N9' if r['base'] in 'AG' else 'N1';bond(i,"C1'",i,base,1.47)
        ring=RINGS.get(r['base'],[])
        for a,b in zip(ring,ring[1:]+ring[:1]):
            if (i,a) in graph and (i,b) in graph:graph[(i,a)].add((i,b));graph[(i,b)].add((i,a))
        extras=[('C4','C5'),('C6','N6')] if r['base']=='A' else [('C4','C5'),('C6','O6'),('C2','N2')] if r['base']=='G' else [('C2','O2'),('C4','N4' if r['base']=='C' else 'O4')]
        for a,b in extras+[('P','OP1'),('P','OP2'),('P','O1P'),('P','O2P'),('P','OP3')]:
            if (i,a) in graph and (i,b) in graph:graph[(i,a)].add((i,b));graph[(i,b)].add((i,a))
        if ring and all(a in atoms for a in ring):
            xyz=np.array([atoms[a] for a in ring]);_,_,v=np.linalg.svd(xyz-xyz.mean(0));dev=float(np.max(np.abs((xyz-xyz.mean(0))@v[-1])))
            if dev>.15:planes.append({'position':i+1,'maximum_deviation_A':dev})
        definitions={'beta':[(i,'P'),(i,"O5'"),(i,"C5'"),(i,"C4'")], 'gamma':[(i,"O5'"),(i,"C5'"),(i,"C4'"),(i,"C3'")],
            'delta':[(i,"C5'"),(i,"C4'"),(i,"C3'"),(i,"O3'")], 'chi':[(i,"O4'"),(i,"C1'"),(i,base),(i,'C4' if r['base'] in 'AG' else 'C2')]}
        if i:definitions['alpha']=[(i-1,"O3'"),(i,'P'),(i,"O5'"),(i,"C5'")]
        if i+1<len(residues):
            if r['chain']!=residues[i+1]['chain']:missing.append({'position':i+1,'issue':'internal_chain_break'})
            bond(i,"O3'",i+1,'P',1.60)
            definitions.update(epsilon=[(i,"C4'"),(i,"C3'"),(i,"O3'"),(i+1,'P')],zeta=[(i,"C3'"),(i,"O3'"),(i+1,'P'),(i+1,"O5'")])
        values={name:torsion([points[p] for p in atoms4]) for name,atoms4 in definitions.items() if all(p in points for p in atoms4)}
        torsions.append({'position':i+1,**values})
    severe=[];keys=list(points);xyz=np.array([points[k] for k in keys])
    for i,j in zip(*np.where(np.triu(np.linalg.norm(xyz[:,None]-xyz[None,:],axis=2)<1.6,1))):
        a,b=keys[i],keys[j]
        if b in graph[a] or any(b in graph[n] for n in graph[a]):continue
        severe.append({'atoms':[[a[0]+1,a[1]],[b[0]+1,b[1]]],'distance_A':float(np.linalg.norm(points[a]-points[b]))})
    helices=[]
    for stem in stems:
        steps=[]
        for (a,b),(c,d) in zip(stem,stem[1:]):
            try:
                aa,bb,cc,dd=[points[(i-1,"C4'")] for i in [a,b,c,d]]
                axis=(cc+dd-aa-bb)/2;axis/=np.linalg.norm(axis)
                u=aa-bb;v=cc-dd;u-=np.dot(u,axis)*axis;v-=np.dot(v,axis)*axis
                if not np.isfinite(axis).all() or min(np.linalg.norm(u),np.linalg.norm(v))<1e-8:raise ValueError('Degenerate helix step')
                steps.append(float(np.degrees(np.arctan2(np.dot(axis,np.cross(u,v)),np.dot(u,v)))))
            except (KeyError,ValueError):steps.append(None)
        helices.append({'pairs':stem,'step_twist_deg':steps,'right_handed':all(v is not None and 5<v<70 for v in steps),
            'mean_twist_deg':float(np.mean([v for v in steps if v is not None])) if any(v is not None for v in steps) else None})
    passed=bool(helices) and all(h['right_handed'] for h in helices) and not any([missing,bonds,angles,planes,severe])
    return {'policy':POLICY,'passed':passed,'state':'unchecked' if not helices else 'passed_backbone_helix_check' if passed else 'failed',
        'missing_atoms_or_breaks':missing,'backbone_bond_outliers':bonds,'backbone_angle_outliers':angles,'base_planarity_outliers':planes,
        'severe_heavy_contacts':severe,'helices':helices,'torsions':torsions,
        'scope':'local geometry and supported A-form stem handedness screening; torsions descriptive, not RNA suite/MolProbity or experimental fold validation',
        'thresholds':{'bond_deviation_A':.25,'backbone_angle_deviation_deg':25,'base_nonplanarity_A':.15,'severe_nonbonded_A':1.6,'stem_step_twist_deg':[5,70]}}
