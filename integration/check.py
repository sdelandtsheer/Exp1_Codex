"""Audit row selectors, metric units, table denominators and deliverable agreement."""
import csv
import hashlib
import io
import json
import re
import subprocess
import sys
import zipfile
from pathlib import Path
import numpy as np
import pandas as pd

I=Path(__file__).resolve().parent
P=I/'paper'
R=I/'results'


def read(path):
    return pd.read_csv(path,sep='\t',keep_default_na=False)


def ledger():
    md=(P/'SPACECLONES.md').read_text(encoding='utf-8')
    claims=read(P/'claims.tsv')
    assert claims.claim.is_unique and claims.claim.min()==1
    assert claims.claim.max()==len(claims)
    tables={}
    for c in claims.itertuples():
        if c.source not in tables:
            tables[c.source]=pd.read_csv(I/c.source,sep='\t')
        z=tables[c.source]
        for k,v in json.loads(c.selector).items():
            z=z[z[k]==v]
        assert len(z)==1,c
        x=float(z.iloc[0][c.column])
        assert np.isclose(x,c.raw,rtol=1e-12,atol=1e-12),c
        code=str(c.format)
        value=str(int(x)) if code=='n' else (f"{100*x:.{code[1:]}f}" if code.startswith('p') else f"{x:.{code}f}")
        assert c.unit and float(value)==float(c.printed) and value in md,c
        for k,v in json.loads(c.denominators).items():
            assert str(z.iloc[0][k])==v
    bib=read(P/'bibliography.tsv')
    assert len(bib)==bib.id.nunique()
    refs=read(I/'literature/references.tsv').set_index('id')
    main,back=md.split('## References\n')
    ordered=[int(n) for ns in re.findall(r'\[([0-9, ]+)\]',main) for n in ns.split(',')]
    assert list(dict.fromkeys(ordered))==bib.number.tolist()==list(range(1,len(bib)+1))
    for b in bib.itertuples():
        assert b.doi==refs.loc[b.id,'doi'] and b.title==refs.loc[b.id,'title']
        assert b.title.rstrip('.') in back and b.url.startswith('http')
        assert b.doi in back if b.doi else b.url in back
    abstract=md.split('## Abstract')[1].split('Keywords')[0]
    assert len(abstract.split())<=350 and 'AI' in main
    assert not re.search(r'(?i)codex|chatgpt|openai|\{#|\[\[',md)
    return dict(claims=len(claims),sources=len(tables),references=len(bib))


def numeric():
    a=read(R/'coverage.tsv')
    assert (a.usable+a.incomplete+a.failed_target==a.planned).all()
    scores=pd.read_parquet(R/'scores.parquet')
    sel=scores.query("split=='test' and rule=='base' and generator=='compact'")
    assert (sel.filter(regex='^(CD4|CD8A|MS4A1|panel)_').to_numpy()>0).all()
    assert scores.tail_underflows.sum()==1
    field=sel.query("method=='Field'")
    assert len(field)==1342 and field.donor.nunique()==10
    f=read(R/'performance.tsv')
    assert np.isclose(f.query("method=='Field' and scope=='available' and arm=='method' and feature=='panel' and effect==0 and metric=='coverage'")['mean'].item(),1342/2600)
    for m in ['Reflect','Rigid','Field','N0','Regrow','Oracle','N0z']:
        one=sel[sel.method==m]
        for scope in ['available','common']:
            sub=one if scope=='available' else one.merge(field[['section','rep']],on=['section','rep'])
            for e in [0,5,10,20,40]:
                v=sub[f'panel_{e}'].le(.05).groupby(sub.donor).mean().mean()
                q=f.query("method==@m and scope==@scope and arm=='method' and feature=='panel' and effect==@e and metric=='nominal'")
                assert np.isclose(q['mean'].item(),v)
    mm=read(R/'m1.tsv')
    assert np.allclose(mm.rate,mm.rejected/mm.placed)
    assert read(R/'attrition.tsv').attempts.sum()==len(pd.read_parquet(R/'placements.parquet'))
    out=read(I/'regions/tables/replay.tsv')
    assert out.mismatches.sum()==0
    return dict(scores=len(scores),region_checks=len(out))


def figures():
    directory=I/'figures'
    cnt=0
    mappings={'1':R/'map.tsv','2ab':R/'paired_sections.tsv','2c':I/'audit/reconciliation.tsv',
              '3a':R/'geometry.tsv','3b':R/'m1.tsv','3c':R/'m1.tsv',
              '4':R/'coverage.tsv','5ab':R/'performance.tsv','5c':R/'roc.tsv',
              '6ab':I/'regions/tables/annotated_splits.tsv','6c':I/'regions/tables/split_summary.tsv',
              '6d':I/'regions/tables/r3_budget.tsv'}
    assert {path.stem for path in (directory/'source').glob('*.csv')}==set(mappings)
    for key,source in mappings.items():
        frame=pd.read_csv(directory/'source'/f'{key}.csv',dtype=str,keep_default_na=False)
        original=pd.read_csv(source,sep='\t')
        saved=pd.read_csv(io.StringIO(original.to_csv(index=False)),dtype=str,keep_default_na=False)
        assert frame.columns.tolist()==saved.columns.tolist()
        # Stable text serialization of all plotted records, including missing cells.
        allrows=set(saved.itertuples(index=False,name=None))
        assert all(r in allrows for r in frame.itertuples(index=False,name=None)),key
        cnt+=len(frame)
    for num in range(1,7):
        a=directory/f'Fig{num}.pdf'
        raw=a.read_bytes()
        assert raw.startswith(b'%PDF') and len(raw)<10_000_000 and b'/FontFile2' in raw
        assert (directory/f'Fig{num}.svg').exists()
    return dict(figure_tables=len(mappings),figure_records=cnt)


def supplement():
    output=P/'Additional_file_1.zip'
    with zipfile.ZipFile(output,'w') as z:
        def add(name,b):
            z.writestr(zipfile.ZipInfo(name,date_time=(2026,12,18,0,0,0)),b,compress_type=zipfile.ZIP_DEFLATED)
        for folder in ['results','audit','regions/tables','direction','eligibility','paper','design']:
            for path in sorted((I/folder).glob('*.tsv')):
                if folder=='audit' and path.name in ['geo.tsv','inputs.tsv','hashes.tsv','shared_inputs.tsv','permissions.tsv','claim_checks.tsv']:
                    continue
                text=io.StringIO()
                csv.writer(text,lineterminator='\n').writerows(csv.reader(io.StringIO(path.read_text(encoding='utf-8-sig')),delimiter='\t'))
                add(path.relative_to(I).with_suffix('.csv').as_posix(),text.getvalue().encode('utf-8'))
        for path in sorted((I/'figures/source').glob('*.csv')):
            add(path.relative_to(I).as_posix(),path.read_text(encoding="utf-8").encode())
        for name in ['REPRODUCE.md','INPUTS.md','requirements.txt','design/lock.json','design/specification.md','design/probes.md','design/stress.md','design/corrections.md']:
            add(name,(I/name).read_text(encoding="utf-8").encode())
        add('README.txt',b'Additional file 1. Each TSV cited by the ledger has the same relative path here with a CSV extension. Select rows by the JSON selector, then use column and format. Rates are fractions before formatting. p1 and p2 multiply by 100. n denotes counts. Other numbers set decimal places. Figure source tables use figure number and panel letter. Blank estimates denote unavailable observations. See REPRODUCE.md and the repository for code and large Parquet files.')
    assert output.stat().st_size<=20_000_000
    with zipfile.ZipFile(output) as z:
        assert z.testzip() is None
        assert all(Path(src).with_suffix('.csv').as_posix() in z.namelist()
                   for src in read(P/'claims.tsv').source.unique())


if __name__=='__main__':
    report={**ledger(),**numeric(),**figures()}
    checker=I.parent/'spaceclones/tools/check_article.py'
    info=subprocess.check_output([sys.executable,str(checker),str(P/'SPACECLONES.pdf'),str(P/'SPACECLONES.docx'),
            '--figures','6','--ban','codex','--ban','chatgpt','--ban','openai'],text=True)
    report.update(json.loads(info))
    supplement()
    report['files']={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(P.glob('*')) if p.name!='checks.json'}
    (P/'checks.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report)
