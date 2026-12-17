"""Report compiler. Each evidence source degrades independently if absent."""
import json
import re
import traceback
from pathlib import Path
import pandas as pd
from . import manuscript


def md(df):
    return df.to_markdown(index=False,floatfmt='.4g').replace('nan ','— ') if len(df) else 'No evaluable rows.'


def asset(root,i):
    for p in (root/'results').glob(f'E*/figures/Fig{i}.png'):
        return '../'+p.relative_to(root).as_posix()
    return None


def metadata(root,state,cfg):
    # Archive all parameters and section provenance used by the article.
    from . import sim_reference as r
    from .controller import setup
    spec = dict(protocol=state['protocol_version'],alpha=cfg['alpha'],draws=cfg['mc_draws'],
                boot=cfg['bootstrap_draws'],seed=cfg['seed'],toy_seed=r.SEED+1,
                n=r.R,m=r.M,width=r.W,signal=r.GENES[1][0],rho=r.RHO_MAIN,size=r.N_MAIN,
                sizes=r.SIZES,effects=r.EFFECTS,config=cfg)
    (root/'results/design.json').write_text(json.dumps(spec,indent=2))
    (root/'results/run.json').write_text(json.dumps(state,indent=2))
    if (root/'reports/ENVIRONMENT.md').exists():
        (root/'results/environment.txt').write_text((root/'reports/ENVIRONMENT.md').read_text(encoding='utf-8-sig'),encoding='utf8')
    (root/'results/versions.txt').write_text((root/'requirements.txt').read_text(),encoding='utf8')


def run(root,state,cfg):
    dest = root/'reports'
    base = root/'results'
    errors = []
    def attempt(tag,fn,default='Unavailable. See the failure log.'):
        try:
            return fn()
        except Exception:
            errors.append(tag)
            (base/f'FINALISE/logs/{tag}.txt').write_text(traceback.format_exc(),encoding='utf8')
            return default
    def tsv(name):
        p = base/name
        if not p.exists() or p.stat().st_size<3:
            return pd.DataFrame()
        return pd.read_csv(p,sep='\t',keep_default_na=False)
    def read(name):
        p = base/name
        return json.loads(p.read_text(encoding='utf8')) if p.exists() else {}
    attempt('metadata',lambda:metadata(root,state,cfg))
    from . import viz,supplement
    attempt('geometry_strata',lambda:supplement.geometry(root,cfg['seed']))
    attempt('nuclear_pairs',lambda:supplement.paired(root,cfg['seed']))
    attempt('benchmark_summary',lambda:supplement.benchmark(root,cfg['seed']))
    if (base/'E0/tables/summary.tsv').exists():
        attempt('Fig1',lambda:viz.toy(root))
    if (base/'E1/tables/clone_geometry.parquet').exists() or (base/'E2/tables/spillover.tsv').exists():
        from . import spill
        attempt('Fig2',lambda:spill.figure(root))
    attempt('Fig3',lambda:viz.benchmark(root))
    if (base/'E4/tables/selection.json').exists():
        from . import nulls
        attempt('Fig5',lambda:nulls.figure(root))
        attempt('scores',lambda:viz.score_panel(root,cfg['seed']))
    attempt('Fig6',lambda:viz.reanalysis(root))
    figures = {i:asset(root,i) for i in range(1,8)}
    gates = {i:read(f'gates/G{i}.json') for i in range(5)}
    adm = tsv('admission.tsv')
    flags,v = state['flags'],state['verdicts']
    steps = pd.DataFrame([dict(step=k,status=r['status'] if k!='FINALISE' else 'report build',
                       attempts=r.get('attempts',0),core_hours=r.get('core_hours',0),note=r.get('note',''))
                       for k,r in state['steps'].items()])
    steps.to_csv(base/'steps.tsv',sep='\t',index=False)
    g2 = gates[2].get('inputs',{})
    e3 = pd.DataFrame(g2.get('platforms',[])).drop(columns=['candidates','exact_strata','fpr_rows'],errors='ignore')
    primary = e3[e3.state=='released'] if len(e3) else e3
    scale = read('E3/tables/scale.json')
    checks = tsv('E3/tables/instrument_check.tsv')
    deviations = ['# Deviations and unavailable analyses','']
    source = dest/'RUN_NOTES.md'
    if source.exists():
        deviations.append(source.read_text(encoding='utf8'))
    for k,r in state['steps'].items():
        if r['status'] in ['failed','partial']:
            deviations.append(f"- {k} was {r['status']}. {r.get('note','')}")
    if len(checks):
        dropped = checks[~checks.passed]
        deviations.append('## Scattered-label exclusions\n\n'+md(dropped))
    for label,table in [('Unavailable arms','E2/tables/arms.tsv'),('Design coverage','E3/tables/omissions.tsv'),
                        ('Incomplete reference distributions','E4/tables/failures.tsv')]:
        frame = attempt(label.replace(' ',''),lambda:tsv(table),pd.DataFrame())
        if len(frame):
            if 'reason' in frame:
                # Full dependency diagnostics can be many thousands of characters.
                frame['reason'] = frame.reason.map(lambda s:s if len(s)<=200 else s[:200]+'…')
            deviations.append(f'## {label}\n\nFull table in [{table}](../results/{table}).\n\n'+md(frame.head(30)))
    if errors:
        deviations.append('Report component errors logged under results/FINALISE/logs for '+', '.join(errors))
    dev = '\n\n'.join(deviations)
    (dest/'DEVIATIONS.md').write_text(dev,encoding='utf8')
    def key_number():
        if len(primary):
            r=primary.sort_values(['sections','tests'],ascending=False).iloc[0]
            label = 'summed marker tests' if r.gene_class=='score' else r.gene_class+' tests'
            return f"On {r.platform}, {label} rejected the null in {r.rate:.1%} of comparisons (95% interval {r.lo:.1%}–{r.hi:.1%})."
        r=tsv('E0/tables/summary.tsv').query('arch=="regional" and genes==5 and kind=="10x" and rho==.1 and size==100 and method=="naive"').iloc[0]
        return f"In simulated regional tissue, rejection was {r.rate:.1%} (95% interval {r.lo:.1%}–{r.hi:.1%})."
    verification = read('verification.json')
    sections = ['# SPACECLONES run report',f"Outcome **{state['outcome']}**. The protocol selected direction **{state['direction']}**. "+attempt('headline',key_number),
                '[Article (PDF)](MANUSCRIPT.pdf) · [Article (Markdown)](MANUSCRIPT.md) · [Claim ledger](claims.tsv) · [Handover](HANDOVER.md)',
                '## Execution',md(steps),'Scale selection in [pilot results](../results/E3/tables/scale.json). '+str(scale) if scale else 'No pilot available.',
                verification.get('test_summary','Test results have not been recorded.'),
                (base/'environment.txt').read_text(encoding='utf8') if (base/'environment.txt').exists() else 'Hardware record unavailable.',
                '## Dataset admission',md(adm),'## Decisions']
    for i,gate in gates.items():
        if not gate:
            sections.append(f'G{i} unavailable. See execution record.')
            continue
        sections.append(f"### G{i} · {gate['question']}\n\n{gate['thresholds']} "
                        f"Verdicts {gate['verdicts'] or 'do not apply'}. Branch **{gate['branch']}**. "
                        f"[Decision rows and intervals](../results/gates/G{i}.json).")
        if i in (0,4):
            sections.append(str(gate['inputs']))
        elif i==1:
            sections.append(md(pd.DataFrame(gate['inputs'])))
        elif i==2:
            sections.extend([md(e3),md(pd.DataFrame(g2.get('mechanism',[])))])
            if (base/'E3/figures/primary_endpoints.png').exists():
                sections.append('![Primary endpoints](../results/E3/figures/primary_endpoints.png)')
                sections.append('Filled points show the larger rate used for the primary decision. Circles resample sections. '
                                'Diamonds resample placements, conditional on the observed sections. '
                                '[Endpoint table](../results/E3/tables/primary_endpoints.tsv).')
                sections.append(f"Correction sufficiency was {flags.get('corrections_sufficient')}. "
                                'Checks are limited to available measurement states.')
        else:
            sections.append(str(gate['inputs'].get('quality','No null evaluated.')))
    sections.append('## Experiment results')
    for i,file in enumerate(['E0/tables/checks.tsv','E1/tables/clone_geometry.parquet','E2/tables/spillover.tsv',
          'E3/tables/fpr.parquet','E4/tables/calibration.parquet','E5/tables/fidelity.tsv','E6/tables/retention.tsv','E7/tables/applications.tsv']):
        path = base/file
        sections.append(f'### E{i} · '+state['steps'].get('E'+str(i),{}).get('note',''))
        if path.exists():
            def main_table():
                frame = pd.read_parquet(path) if path.suffix=='.parquet' else tsv(file)
                return f'First rows of the [full table](../results/{file}).\n\n'+md(frame.head(16))
            sections.append(attempt(f'E{i}',main_table))
        else:
            sections.append('No table. See the execution record.')
        if i==0:
            sections.append(attempt('toytable',lambda:md(tsv('E0/tables/summary.tsv').query(
                'genes==5 and kind=="10x" and size==100 and rho==.1 and effect==0'))))
        if i==3:
            placement = tsv('E3/tables/placement_by_platform.tsv')
            if len(placement):
                sections.append('Primary geometry by platform and size. Scheduled and represented count sections. '
                                'Planned and placed count labels. [Coverage by section](../results/E3/tables/placement_coverage.tsv).')
                sections.append(md(placement[placement.generator==gates[2].get('generator')]))
            for name,caption in [('discoveries','Adjusted discoveries and direction of marginal foreign calls'),
                                 ('matched_geometries','Matched section and size comparisons across generators'),
                                 ('paired_sensitivity','Exploratory paired contrasts, separate from G2'),
                                 ('by_geometry','Generators by gene class and platform'),
                                 ('interaction_summary','Neighbour interactions per null label')]:
                linked = 'E3/tables/'+name+'.tsv'
                if (base/linked).exists():
                    sections.append(f'[{caption}](../results/{linked}).')
                    if name in ['discoveries','paired_sensitivity']:
                        sections.append(md(tsv(linked)))
        if i==4 and gates[3].get('inputs',{}).get('rows'):
            rows = pd.DataFrame(gates[3]['inputs']['rows'])
            sections += ['Coverage and calibration by platform. An absent estimate indicates that no eligible placements contributed.',
                         md(rows[rows.scenario=='base'])]
            resolution = tsv('E4/tables/draw_sensitivity.tsv')
            if len(resolution):
                subset = resolution[(resolution.scope=='platform') & (resolution.alpha==cfg['alpha'])]
                sections += ['[Sensitivity to Monte Carlo resolution](../results/E4/tables/draw_sensitivity.tsv) '
                             'uses the primary platform strata and all filtered individual genes. '
                             'Rates use only matched reference distributions. [Failures by reason](../results/E4/tables/draw_sensitivity_failures.tsv).',
                             md(subset[['platform','null','targets','matched','tests','rate_199','rate_399','difference','low','high','mismatch']])]
                if (base/'E4/figures/score_rates.png').exists():
                    sections += ['[Secondary summed-marker analysis](../results/E4/tables/score_sensitivity.tsv) '
                                 'on placements with successful reference draws at both resolutions. '
                                 '[Marker panels](../results/E4/tables/score_sensitivity_panels.tsv).',
                                 '![Summed scores and coverage](../results/E4/figures/score_rates.png)']
        if i==5 and (base/'E5/tables/calls.parquet').exists():
            sections.append('[All reproduced statistics and local sensitivity results](../results/E5/tables/calls.parquet).')
            if (base/'E5/tables/source_sensitivity.tsv').exists():
                source_check = tsv('E5/tables/source_sensitivity.tsv')
                sections.append('[Population check](../results/E5/tables/source_sensitivity.tsv) motivated by the '
                                '[source code audit](../results/E5/tables/source_audit.tsv). This is separate from the fidelity gate.')
                sections.append(md(source_check[source_check.target==True][['gene','lineage_i','protocol_spatial_i','source_spatial_i']]))
        for j in {0:[1],2:[2],3:[3,4],4:[5],5:[6],7:[7]}.get(i,[]):
            sections.append(f'![Figure {j}]({figures[j]})' if figures[j] else
                            f'Figure {j} omitted. No corresponding figure available for this run.')
    sections += ['## Hypotheses',md(pd.DataFrame([dict(question=h,verdict=v[h],evidence=f'G{i}',
         borderline=gates[i].get('borderline',False) if h!='H3' else any(r['borderline'] for r in g2.get('mechanism',[])))
            for h,i in zip(v,[1,2,2,3,4])])),dev]

    limitations = ('Thresholds preceded real-data analysis and were not externally registered. The simulation parameters were chosen. '
                   'Its relocation control knows the growth rule. Eligible-cell definition, neighbourhood structure and measurement error '
                   'are linked. A clone confined to one region cannot identify a lineage effect conditional on location. '
                   'Marker selection using in-situ interiors can retain both ambient RNA and tissue gradients. '
                   'Sections can share donors, so a section bootstrap does not quantify between-donor variation. '
                   'After-measurement spikes can overstate sensitivity. Published labels may have spatially correlated errors. '
                   'Only one imaging study contributed clone labels. Software, file formats and missing independent references limited comparisons. '
                   'Some citations rely on abstracts and supplied metadata. Dataset authors were not consulted.')
    sections += ['## Limitations',limitations,'## Outstanding work',
        'The scope of each untested arm is recorded above. A causal attribution needs orthogonal measurements, '
        'independent tissue replicates and spatially overlapping lineages. Verify the matched references, '
        'all data terms and scoring fidelity before interpreting exploratory results.',
        '## Literature', 'See [search record](LITERATURE.md) and [bibliography](../results/EL/bibliography.tsv).']
    fidelity = tsv('E5/tables/fidelity.tsv')
    breadth = 0
    instrument = shapes = False
    if (base/'E3/tables/clone_metrics.parquet').exists() and len(checks):
        frame = pd.read_parquet(base/'E3/tables/clone_metrics.parquet',
                                 columns=['dataset','platform','section_id','test','generator']).drop_duplicates()
        breadth = int((frame.drop_duplicates(['dataset','section_id']).groupby('platform').size()>=3).sum())
        ok = frame.merge(checks,how='left',on=['platform','dataset','section_id','test'])
        instrument = bool(len(ok) and ok.passed.eq(True).all())
        shapes = bool((frame.generator=='transplant').any())
    checklist = {'Breadth':breadth>=2,'Instrument':instrument,'Real shapes':shapes,
        'Mechanism':len(g2.get('mechanism',[]))>=2,
        'Remedy':state.get('direction') in ('D','C') or (flags.get('null_quality')=='calibrated' and flags.get('too_conservative') is False),
        'Positive control':bool(gates[4].get('inputs',{}).get('retention',[])),
        'Re-analysis':bool(len(fidelity) and (fidelity.fidelity=='ok').any()),
        'Reproducible':read('verification.json').get('clean_rebuild',False),
        'No open deviation':not flags.get('parameter_changed',False)}
    score = sum(checklist.values())
    rating = 'Draft suitable for submission after handover checks' if score>=7 else (
        'Draft needs additional analyses' if score>=4 else 'Technical report')
    (base/'assessment.json').write_text(json.dumps(dict(criteria=checklist,score=score,rating=rating),indent=2))
    sections += ['## Self-assessment',*['- '+k+' — '+('yes' if v else 'no') for k,v in checklist.items()],
                 f'**{score} of {len(checklist)}. {rating}.**']
    (dest/'FINAL_REPORT.md').write_text('\n\n'.join(sections)+'\n',encoding='utf8')
    hand = ['# Before any release','Read the draft against [claims.tsv](claims.tsv), including the analysis denominators.',
        'Verify the SOUR preprint and each source available only as an abstract or protocol entry. Review the [literature record](LITERATURE.md) and check corrections, especially Wang and Russell.',
        'Resolve all data licences and permissions, including sources with no terms stated. Exclude restricted derivatives.',
        'Contact the authors of every study re-examined before a preprint and share the relevant tables with them.',
        'Decide authorship, venue, responsibility for the analysis and required AI disclosures. Only then consider deposition or submission.']
    if flags.get('null_quality')!='calibrated':
        hand.append('No null certified across the required scenarios. Review missing placements, matching failures, calibration and positive controls before making any recommendation.')
    if len(fidelity):
        hand.append('Review the PEtracer raw-count population, graph construction and the failed spatial target with the authors. Share the [fidelity table](../results/E5/tables/fidelity.tsv), [call table](../results/E5/tables/calls.parquet) and any population checks with them before release.')
    if not checklist['Reproducible']:
        hand.append('Verify the raw manifests and reproduce the full workflow and test suite from a clean checkout before release. The current record does not certify that step.')
    if flags.get('too_conservative') is True:
        hand.append('Resolve the power loss flagged by G4.')
    (dest/'HANDOVER.md').write_text('\n\n'.join(hand)+'\n',encoding='utf8')
    manuscript.run(root,state,figures,gates,limitations)
    def pdf():
        from . import typeset
        typeset.build(root)
    attempt('PDF',pdf)
