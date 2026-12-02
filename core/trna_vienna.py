"""One-shot existing Windows ViennaRNA adapter; input/output is JSON on stdin/stdout."""
import json
import os
from pathlib import Path
import re
import sys
import tempfile
import uuid
import RNA

def main():
    data=json.load(sys.stdin);seq=data['sequence'];display=data.get('display_sequence',seq)
    if not re.fullmatch('[ACGU]{8,510}',seq) or not display.startswith(seq) or display[len(seq):] not in {'','CCA'}:raise ValueError('Invalid helper sequence')
    root=Path(os.environ.get('TRNA_VIENNA_TMP') or Path(tempfile.gettempdir())/'structrfm-trna-vienna');root.mkdir(parents=True,exist_ok=True)
    fc=RNA.fold_compound(seq);mfe_structure,mfe=fc.mfe();fc.exp_params_rescale(mfe);_,ensemble=fc.pf()
    structures={**data.get('structures',{}),'vienna_mfe':mfe_structure};plots={};evaluations={}
    for name,structure in structures.items():
        if len(structure)!=len(seq) or not re.fullmatch('[().]+',structure):raise ValueError('Invalid helper structure')
        svg_path=root/(uuid.uuid4().hex+'.svg')
        try:
            if not RNA.svg_rna_plot(display,structure+'.'*(len(display)-len(seq)),str(svg_path)):raise RuntimeError('ViennaRNA SVG generation failed')
            svg=svg_path.read_text(encoding='utf8');svg=re.sub(r'<script\b[\s\S]*?</script>','',svg,flags=re.I)
            svg=re.sub(r'\s+on\w+\s*=\s*([\"\']).*?\1','',svg,flags=re.I)
            plots[name]=svg
        finally:
            if svg_path.exists():svg_path.unlink()
        evaluations[name]=float(fc.eval_structure(structure))
    json.dump({'version':RNA.__version__,'mfe_kcal_mol':float(mfe),'mfe_per_nt':float(mfe)/len(seq),'ensemble_free_energy_kcal_mol':float(ensemble),'mfe_structure':mfe_structure,'structure_evaluation_kcal_mol':evaluations,'plots':plots,'temperature_celsius':37.0,'folded_sequence':seq,'cca_in_energy_calculation':False if len(display)>len(seq) else None},sys.stdout,allow_nan=False)
if __name__=='__main__':main()
