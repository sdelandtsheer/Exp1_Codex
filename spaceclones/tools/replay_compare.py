"""Compare a clean reconstruction to the archived scientific outputs.

Usage from the project directory: python tools/replay_compare.py data/r/spaceclones
Checks use keys, never rounded text from the paper. Wall-clock logs, fingerprints,
resource metadata, figures and PDF/Parquet metadata need not match byte for byte.
"""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd

TABLES = {
    'admission.tsv':'dataset',
    'E0/tables/summary.tsv':'arch genes kind rho size effect method',
    'E0/tables/checks.tsv':'step arch metric',
    'E1/tables/clone_geometry.parquet':'dataset section_id label clone_id graph confidence threshold',
    'E2/tables/spillover.tsv':'dataset section_id segmentation ratio',
    'E2/tables/sensitivity.tsv':'dataset section_id segmentation ratio',
    'E3/tables/instrument_check.tsv':'dataset section_id test',
    'E3/tables/fpr.parquet':'platform test gene_class size generator state alpha',
    'E3/tables/fdr_hits.parquet':'dataset section_id test generator size state quantile',
    'E3/tables/masks.parquet':'dataset section_id generator size state clone',
    'E3/tables/interactions.parquet':'dataset section_id generator size state clone target',
    'E3/tables/h3_contrasts.tsv':'contrast',
    'E4/tables/calibration.parquet':'platform null size generator scenario alpha',
    'E4/tables/misspecification.parquet':'platform null size generator scenario alpha',
    'E4/tables/power.parquet':'platform null size generator scenario effect',
    'E4/tables/coverage.tsv':'platform null size generator scenario',
    'E4/tables/score_sensitivity.tsv':'platform dataset section_id null size scope alpha',
    'E4/tables/draw_sensitivity.tsv':'platform dataset section_id null size scope alpha',
    'E5/tables/calls.parquet':'study gene confidence',
    'E5/tables/fidelity.tsv':'study confidence',
    'E5/tables/source_sensitivity.tsv':'study gene',
    'E6/tables/retention.tsv':'study',
}

def load(root, key):
    p = root/'results'/key
    data = pd.read_parquet(p) if p.suffix=='.parquet' else pd.read_csv(p,sep='\t')
    if 'indices' in data:
        data['indices'] = data.indices.map(lambda a:hashlib.sha256(np.asarray(a,dtype='<i8').tobytes()).hexdigest())
    data = data.drop(columns=['seconds'],errors='ignore')
    return data.sort_values(TABLES[key].split(),kind='stable',ignore_index=True)

def compare(root, replica):
    result = []
    for key in TABLES:
        left, right = load(root,key), load(replica,key)
        assert not left.duplicated(TABLES[key].split()).any(), f'Nonunique key in {key}'
        errors = []
        largest = 0.
        for col in left.columns.union(right.columns):
            if col not in left or col not in right or len(left)!=len(right):
                errors.append(col)
                continue
            x, y = left[col],right[col]
            if x.equals(y):
                continue
            if (pd.api.types.is_numeric_dtype(x) and pd.api.types.is_numeric_dtype(y)
                    and np.allclose(x,y,rtol=0,atol=1e-10,equal_nan=True)):
                diff = np.abs(x.astype(float)-y.astype(float)).dropna()
                if len(diff):
                    largest=max(largest,float(diff.max()))
            else:
                errors.append(col)
        result.append(dict(table=key,original=len(left),rebuild=len(right),columns=left.shape[1],
                           agreement=not errors,disagreements=','.join(errors),max_tolerated_abs=largest))
    for gate in range(5):
        path = f'gates/G{gate}.json'
        a,b = [json.loads((project/'results'/path).read_text(encoding='utf8')) for project in (root,replica)]
        unequal = [field for field in ('verdicts','branch','inputs') if a[field]!=b[field]]
        result.append(dict(table=path,original=1,rebuild=1,columns=3,
                           agreement=not unequal,disagreements=','.join(unequal),max_tolerated_abs=0.))
    return pd.DataFrame(result)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('checkout',type=Path)
    opt = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    if root.samefile(opt.checkout):
        raise SystemExit('Specify an independent checkout')
    comparison = compare(root,opt.checkout)
    out = root/'results/revision/rebuild'
    out.mkdir(exist_ok=True,parents=True)
    comparison.to_csv(out/'comparison.tsv',sep='\t',index=False)
    print(comparison.to_string(index=False))
    if not comparison.agreement.all():
        raise SystemExit('Review differences before drawing conclusions')

if __name__=='__main__':
    main()
