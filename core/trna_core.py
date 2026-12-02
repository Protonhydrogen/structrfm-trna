"""Scientific input/coordinate contracts; no heavyweight model imports."""
from __future__ import annotations
import csv
import hashlib
import io
import re

MAX_LENGTH=510
REGION_ORDER=['acceptor_stem','d_stem','d_loop','anticodon_stem','anticodon_loop','variable_region','t_stem','t_loop','discriminator','cca','linker','unassigned']

def region_for(label):
    if label is None:return 'unassigned'
    n=int(re.match(r'\d+',label).group())
    if 1<=n<=7 or 66<=n<=72:return 'acceptor_stem'
    if 10<=n<=13 or 22<=n<=25:return 'd_stem'
    if 14<=n<=21:return 'd_loop'
    if 27<=n<=31 or 39<=n<=43:return 'anticodon_stem'
    if 32<=n<=38:return 'anticodon_loop'
    if 44<=n<=48:return 'variable_region'
    if 49<=n<=53 or 61<=n<=65:return 't_stem'
    if 54<=n<=60:return 't_loop'
    if n==73:return 'discriminator'
    if 74<=n<=76:return 'cca'
    return 'linker'

def normalize_record(record, options=None):
    options=options or {}
    name=str(record.get('id') or '').strip()
    if not name or len(name)>100 or any(c in name for c in '/\\') or any(ord(c)<32 for c in name) or name in {'.','..'}:
        raise ValueError('Sequence ID must be 1–100 characters without path separators or control characters')
    raw=str(record.get('sequence',''))
    seq=re.sub(r'\s+','',raw).upper()
    invalid=sorted(set(seq)-set('ACGUT'))
    if invalid:raise ValueError(f'{name}: unsupported bases {", ".join(invalid)}; use unmodified A/C/G/U (DNA T is recorded and converted)')
    converted='T' in seq
    seq=seq.replace('T','U')
    mode=record.get('cca_mode') or options.get('cca_mode','feature')
    if mode not in {'feature','mature','as_is'}:raise ValueError('cca_mode must be feature, mature or as_is')
    if mode=='mature':
        if not seq.endswith('CCA'):raise ValueError(f'{name}: mature input must contain its explicit terminal CCA')
        seq=seq[:-3]
    if not 8<=len(seq)<=MAX_LENGTH:raise ValueError(f'{name}: inference length must be 8–{MAX_LENGTH} nt; input is never truncated')
    display=seq+('CCA' if mode!='as_is' and options.get('append_cca_display',True) else '')
    labels=record.get('position_labels') or options.get('position_labels')
    if isinstance(labels,str):labels=[s for s in re.split(r'[\s,;]+',labels.strip()) if s]
    if labels:
        labels=[str(s).strip() for s in labels]
        if len(labels)!=len(seq) or len(set(labels))!=len(labels) or any(not re.fullmatch(r'\d{1,3}[a-z]?',s) for s in labels):
            raise ValueError(f'{name}: position_labels must contain one unique tRNA label per inference nucleotide')
        if all(x in labels for x in ['34','35','36']) and not (labels.index('35')==labels.index('34')+1 and labels.index('36')==labels.index('34')+2):
            raise ValueError('Anticodon labels 34/35/36 must be consecutive')
    else:labels=[None]*len(seq)
    position_map=[{'sequence_index':i+1,'position_label':label,'region':region_for(label)} for i,label in enumerate(labels)]
    known={'id','sequence','cca_mode','position_labels','metadata'}
    metadata={**record.get('metadata',{}),**{k:v for k,v in record.items() if k not in known}}
    return {'id':name,'raw_sequence':raw,'sequence':seq,'display_sequence':display,'length_nt':len(seq),'gc_fraction':(seq.count('G')+seq.count('C'))/len(seq),
            'base_counts':{b:seq.count(b) for b in 'ACGU'},'cca_mode':mode,'cca_added_display':len(display)>len(seq),'feature_endswith_cca':seq.endswith('CCA'),
            'normalization':{'t_to_u':converted,'whitespace_removed':bool(re.search(r'\s',raw)),'uppercase_applied':raw!=raw.upper()},
            'position_map':position_map,'metadata':metadata,'sequence_sha256':hashlib.sha256(seq.encode('ascii')).hexdigest()}

def parse_records(text, fmt='auto', options=None):
    if not isinstance(text,str) or not text.strip():raise ValueError('Provide at least one sequence')
    if len(text.encode('utf8'))>2_000_000:raise ValueError('Input exceeds 2 MB')
    fmt=fmt.lower()
    if fmt=='auto':fmt='fasta' if text.lstrip().startswith('>') else ('tsv' if '\t' in text.splitlines()[0] else 'csv' if ',' in text.splitlines()[0] else 'sequence')
    records=[]
    if fmt=='fasta':
        current=None
        for line in text.splitlines():
            line=line.strip()
            if not line:continue
            if line.startswith('>'):
                header=line[1:].strip()
                if not header:raise ValueError('FASTA header is empty')
                current={'id':header.split()[0],'sequence':'','description':header}
                records.append(current)
            elif current is None:raise ValueError('FASTA sequence appears before its header')
            else:current['sequence']+=line
    elif fmt in {'csv','tsv'}:
        reader=csv.DictReader(io.StringIO(text.lstrip('\ufeff')),delimiter='\t' if fmt=='tsv' else ',')
        if not reader.fieldnames or not {'id','sequence'}<=set(reader.fieldnames):raise ValueError('Sequence table requires id and sequence columns')
        records=list(reader)
        if any(None in r for r in records):raise ValueError('Malformed sequence table')
    elif fmt=='sequence':records=[{'id':(options or {}).get('id','tRNA_1'),'sequence':text}]
    else:raise ValueError('format must be auto, sequence, fasta, csv or tsv')
    if not records or len(records)>10000:raise ValueError('Provide 1–10,000 sequence records')
    out=[normalize_record(r,options) for r in records]
    ids=[r['id'] for r in out]
    if len(set(ids))!=len(ids):raise ValueError('Duplicate sequence IDs are not allowed')
    return out

def pairs_from_dbn(structure):
    opens='([{<'; closes=')]}>'; stacks={x:[] for x in opens}; pairs=[]
    for i,c in enumerate(structure,1):
        if c in opens:stacks[c].append(i)
        elif c in closes:
            opening=opens[closes.index(c)]
            if not stacks[opening]:raise ValueError('Unbalanced dot-bracket structure')
            pairs.append([stacks[opening].pop(),i])
        elif c!='.':raise ValueError('Unsupported dot-bracket character')
    if any(stacks.values()):raise ValueError('Unbalanced dot-bracket structure')
    return sorted(pairs)

def structure_metrics(sequence,structure,position_map=None):
    if len(sequence)!=len(structure):raise ValueError('Sequence and structure lengths differ')
    pairs=pairs_from_dbn(structure)
    canonical=sum(sequence[i-1]+sequence[j-1] in {'AU','UA','GC','CG'} for i,j in pairs)
    wobble=sum(sequence[i-1]+sequence[j-1] in {'GU','UG'} for i,j in pairs)
    regions={}
    if position_map:
        for i,j in pairs:
            a,b=position_map[i-1]['region'],position_map[j-1]['region']
            if a==b and a.endswith('_stem'):regions[a]=regions.get(a,0)+1
    return {'pairs':pairs,'pair_count':len(pairs),'paired_fraction':2*len(pairs)/len(sequence),'canonical_pair_count':canonical,'gu_pair_count':wobble,'other_pair_count':len(pairs)-canonical-wobble,'stem_pairs_by_region':regions}

def compare_structures(reference,variant,index_map=None):
    ref={tuple(p) for p in pairs_from_dbn(reference)}
    alt={tuple(p) for p in pairs_from_dbn(variant)}
    if index_map is not None:
        alt={tuple(sorted((index_map.get(i, -i),index_map.get(j, -j)))) for i,j in alt}
    lost=sorted(ref-alt);gained=sorted(alt-ref)
    return {'pairs_lost':[list(p) for p in lost],'pairs_gained':[list(p) for p in gained],'base_pair_distance':len(lost)+len(gained)}

def align_sequences(a,b):
    """Global alignment, +2 match/-1 mismatch/-2 gap; ties flagged for indels."""
    n,m=len(a),len(b); score=[[0]*(m+1) for _ in range(n+1)]; ways=[[0]*(m+1) for _ in range(n+1)]
    ways[0][0]=1
    for i in range(1,n+1):score[i][0]=-2*i;ways[i][0]=1
    for j in range(1,m+1):score[0][j]=-2*j;ways[0][j]=1
    for i in range(1,n+1):
        for j in range(1,m+1):
            vals=[score[i-1][j-1]+(2 if a[i-1]==b[j-1] else -1),score[i-1][j]-2,score[i][j-1]-2]
            best=max(vals);score[i][j]=best
            ways[i][j]=min(2,sum(c for v,c in zip(vals,[ways[i-1][j-1],ways[i-1][j],ways[i][j-1]]) if v==best))
    i,j=n,m;aa=[];bb=[]
    while i or j:
        if i and j and score[i][j]==score[i-1][j-1]+(2 if a[i-1]==b[j-1] else -1):aa.append(a[i-1]);bb.append(b[j-1]);i-=1;j-=1
        elif i and score[i][j]==score[i-1][j]-2:aa.append(a[i-1]);bb.append('-');i-=1
        else:aa.append('-');bb.append(b[j-1]);j-=1
    return ''.join(reversed(aa)),''.join(reversed(bb)),ways[n][m]>1

def compare_records(reference,variant,mode='alignment'):
    if mode not in {'alignment','position'}:raise ValueError('Unknown comparison mode')
    if mode=='position':
        if len(reference['sequence'])!=len(variant['sequence']):raise ValueError('Position comparison requires equal-length substitution variants')
        a,b,ambiguous=reference['sequence'],variant['sequence'],False
    else:a,b,ambiguous=align_sequences(reference['sequence'],variant['sequence'])
    mutations=[];mapping={};i=j=0
    for x,y in zip(a,b):
        if x!='-':i+=1
        if y!='-':j+=1
        if x!='-' and y!='-':mapping[j]=i
        if x==y:continue
        label=reference['position_map'][i-1]['position_label'] if x!='-' else None
        mutations.append({'type':'insertion' if x=='-' else 'deletion' if y=='-' else 'substitution','reference_index':i if x!='-' else None,'variant_index':j if y!='-' else None,'position_label':label,'reference_base':x if x!='-' else None,'variant_base':y if y!='-' else None})
    indel=any(m['type']!='substitution' for m in mutations)
    return {'reference_id':reference['id'],'aligned_reference':a,'aligned_variant':b,'alignment_method':'Explicit equal-length positional correspondence (substitution library)' if mode=='position' else 'Needleman-Wunsch match=2 mismatch=-1 gap=-2, diagonal/up/left tie order','alignment_ambiguous':ambiguous and indel,'mutations':mutations,'variant_to_reference':mapping,'mutation_count':len(mutations)}
