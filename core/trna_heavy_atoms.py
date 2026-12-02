"""Canonical heavy atom completeness for this generated unmodified RNA protocol."""
SUGAR={"O5'","C5'","C4'","O4'","C3'","O3'","C1'","C2'","O2'"}
BASES={'A':{'N1','C2','N3','C4','C5','C6','N6','N7','C8','N9'},
       'G':{'N1','C2','N2','N3','C4','C5','C6','O6','N7','C8','N9'},
       'C':{'N1','C2','O2','N3','C4','N4','C5','C6'},
       'U':{'N1','C2','O2','N3','C4','O4','C5','C6'}}

def missing_heavy_atoms(residues):
    missing=[]
    for i,residue in enumerate(residues,1):
        atoms=set(residue['atoms']);base=residue['base']
        if base not in BASES:raise ValueError('Unsupported nucleotide')
        for name in sorted(SUGAR|BASES[base]|{'P'}):
            if name not in atoms:missing.append({'position':i,'atom':name})
        for aliases in [('OP1','O1P'),('OP2','O2P')]:
            if not atoms.intersection(aliases):missing.append({'position':i,'atom':'/'.join(aliases)})
    return missing
