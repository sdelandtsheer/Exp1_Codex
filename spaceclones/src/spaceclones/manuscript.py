"""Compile study-specific prose from archived rows. Emit an auditable claim ledger."""
import json
from pathlib import Path
import pandas as pd
import numpy as np


TITLES = {
'A':'Clone geometry and transcript misassignment inflate clone-level inference in spatial transcriptomics',
'B':'Clones are spatial pseudoreplicates: calibrated inference for lineage-resolved spatial transcriptomics',
'C':'Which corrections restore calibrated clone-level tests in spatial transcriptomics? A null-clone benchmark',
'D':'Clone-level tests in spatial transcriptomics hold their error rate under realistic clone geometry and spillover',
'W':'Clone-level inference in spatial transcriptomics is miscalibrated, and current nulls do not repair it',
'T':'SPACECLONES: technical report'}


def rate(r):
    return f"{float(r['rate']):.1%} (95% interval {float(r['lo']):.1%}–{float(r['hi']):.1%})"


def run(root,state,figures,gates,limitations):
    base = root/'results'
    dest = root/'reports'
    ledger,parts = [],[]
    def add(text,source='',row='',fig=''):
        if not text:
            return
        if source:
            for path in source.split('|'):
                if not (base/path).is_file():
                    raise FileNotFoundError(path)
            ledger.append(dict(claim=text,source=source,row=row,figure=fig))
        parts.append(text)
    def table(name):
        p = base/name
        if not p.exists() or p.stat().st_size<3:
            return pd.DataFrame()
        return pd.read_parquet(p) if p.suffix=='.parquet' else pd.read_csv(p,sep='\t',keep_default_na=False)
    def fig(i,caption,src,rows):
        if figures.get(i):
            add(f'![Figure {i}]({figures[i]})')
            add(f'**Figure {i}.** '+caption,src,rows,i)
    from .design import read_design
    design = read_design(base/'design.json')
    direction = state.get('direction') or 'T'
    v = state['verdicts']
    flags = state['flags']
    oper = 'run.json'
    adm = table('admission.tsv')
    valid = adm[adm.status.str.startswith('admitted')] if len(adm) else adm
    toy = table('E0/tables/summary.tsv')
    simsrc = 'E0/tables/summary.tsv'
    focal = toy.query('genes==5 and kind=="10x" and rho==.1 and size==100') if len(toy) else toy
    def sim(name,effect=0,arch='regional'):
        return focal[(focal.method==name)&(focal.effect==effect)&(focal.arch==arch)].iloc[0]
    primary = [r for r in gates[2].get('inputs',{}).get('platforms',[]) if r['state']=='released']
    inputs = gates[2].get('inputs',{})
    selection = gates[3].get('inputs',{})
    changes = gates[4].get('inputs',{}).get('changes',[])
    mask_file = base/'E3/tables/masks.parquet'
    tested = pd.read_parquet(mask_file,columns=['dataset','section_id','generator','platform','size']) if mask_file.exists() else pd.DataFrame()
    add('# '+TITLES[direction])
    add('*Independent methods benchmark · Research draft · Human review pending*')
    if direction=='W' and selection.get('evaluated_candidates')==[]:
        add('**Scope of inference.** No method met the joint coverage and calibration rule in this benchmark. Every candidate lacked results in some required settings. The evidence cannot rule out a useful correction in a particular tissue.','gates/G3.json','evaluated_candidates, quality')
    add('## Abstract')
    summary = ('Related cells often occupy a common region. A test of clonal expression can therefore detect a shared neighbourhood even when ancestry has no effect. ')
    sources = [oper,'design.json']
    if len(tested):
        summary += (f"We placed {len(tested):,} synthetic labels within eligible cell populations on {len(tested[['dataset','section_id']].drop_duplicates())} tissue sections "
                    f"across {tested.platform.nunique()} platforms. ")
        sources.append('E3/tables/masks.parquet')
    if primary:
        if all(r['gene_class']=='score' for r in primary) and gates[2]['generator']=='transplant':
            summary += (f"On the {len(primary)} platforms with eligible marker sets and transferred clone shapes, we tested sums of markers expected in neighbouring cell types. "
                        f"At nominal {design['alpha']:.0%}, mean or rank tests rejected ")+', '.join(
                f"{rate(r)} on {r['platform']}" for r in primary)+'. '
            if any(r['unit']=='clone' for r in primary):
                summary += 'Intervals resample sections or, for '+', '.join(r['platform'] for r in primary if r['unit']=='clone')+', labels within sections. '
        else:
            summary += f"At nominal {design['alpha']:.0%}, mean or rank tests rejected "+', '.join(
                f"{rate(r)} on {r['platform']} ({r['gene_class']})" for r in primary)+'. '
        summary += f"The cross-platform inflation hypothesis was {v['H2'].replace('_',' ')}. "
        sources.append('gates/G2.json')
    elif len(focal):
        summary += f"In simulated regional tissue, the naive test rejected {rate(sim('naive'))} of compact null labels. "
        summary += "The primary real-tissue comparison could not be evaluated. "
        sources.append(simsrc)
    if v['H3']=='inconclusive' and len(inputs.get('mechanism',[]))==2 and inputs['mechanism'][0]['hi']<0 and inputs['mechanism'][1]['lo']>0:
        summary += 'Nuclear counts reduced rejection, but individual foreign markers rejected less often than intrinsic genes. Evidence for misassignment as the cause was inconclusive. '
    else:
        summary += f"The misassignment hypothesis was {v['H3'].replace('_',' ')}. "
    selected = flags.get('selected_null')
    if selected:
        summary += f"{selected} met the {flags['null_quality']} criterion. "
        power = gates[4].get('inputs',{}).get('power',{})
        if selected in power and 'N0' in power:
            summary += (f"Detection of a {selection['power_condition']['effect']:.0%} spike was "
                        f"{power[selected]:.1%} versus {power['N0']:.1%} with scrambling. ")
            sources.append('gates/G4.json')
        if flags.get('too_conservative') is True:
            summary += 'It failed the power or retention safeguard. '
        sources.append('gates/G3.json')
    elif selection:
        summary += 'No alternative met both coverage and calibration requirements. '
        if (base/'E4/tables/score_rates.tsv').is_file():
            rec = table('E4/tables/score_rates.tsv')
            moved = rec[(rec.method=='N2')&(rec.matched>0)]
            if len(moved) and len(rec[(rec.method=='N2')&(rec.matched==0)]):
                values = pd.to_numeric(moved.rate)
                summary += (f"Exploratory rigid relocation yielded {values.min():.1%}–{values.max():.1%} rejection where feasible, "
                            'but was unavailable on '+', '.join(rec.loc[(rec.method=='N2')&(rec.matched==0),'platform'])+'. ')
                sources.append('E4/tables/score_rates.tsv')
        sources.append('gates/G3.json')
    if v['H5']=='supported':
        summary += f"Up to {max(r['fraction'] for r in changes):.1%} of reproduced calls lost support. "
        sources.append('gates/G4.json')
    summary += 'Test realistic null labels on the same tissue and seek replication across independent regions before attributing expression differences to ancestry.'
    add(summary,'|'.join(sources),'Released primary, all included masks, simulation focal setting and gate decisions')
    add('## Introduction')
    bib = 'EL/bibliography.tsv'
    other_bib = 'EL/protocol_references.tsv'
    catalogue = 'EL/collections.tsv'
    collections = table(catalogue)
    names = collections.set_index('dataset').name.to_dict() if len(collections) else {}
    source_keys = collections.set_index('dataset').key.to_dict() if len(collections) else {}
    cited = set()
    add('A clone at the edge of a tumour may express a different set of genes from cells in its centre. Common ancestry is one possible explanation. The cells may also encounter different stromal cells, oxygen supplies and local signals. Even with identical intracellular expression, transcripts assigned across a cell boundary could produce an apparent difference. The question is whether expression is associated with lineage conditional on location. An unconstrained comparison with distant cells also measures differences between locations.')
    add('SpaceBar uses imaged barcode combinations to contrast expression across clones, while PEtracer uses reconstructed ancestry to distinguish lineage from proximity (Kinsler et al., Koblan et al.). Segmentation errors alter differential expression and interaction calls (Mitchel et al.). Spatial differential expression models address correlation and neighbourhood composition (Vasconcelos et al.), extending a broader concern about pseudoreplication in single-cell studies (Zimmerman et al.).',bib,'Kinsler, Koblan, Mitchel, Vasconcelos, Zimmerman')
    add('In a related preprint, Weine et al. describe SOUR, which estimates contributions of ancestry and position jointly. We ask a complementary question. If a synthetic lineage label is placed without using expression, how often does a conventional test declare a difference? A null clone has no causal effect by construction. Its location can still predict expression, so the benchmark evaluates error relative to a lineage interpretation, even when the marginal difference is real.',bib,'Weine, abstract only')
    add('## Results')
    if len(focal):
        ft = 'regional, 5 × 10x, size 100, rho 0.1'
        add('### Shared location changes the null distribution')
        add(f"In the regional model, a score summing {design['signal']} genes enriched in stroma yielded a false-positive rate of {rate(sim('naive'))} for compact clones of {design['size']} cells at {design['rho']:.0%} spillover. For scattered labels the rate was {rate(sim('scattered'))}. The corresponding compact-clone rate with stromal islands was {rate(sim('naive',arch='blobs'))}. The architecture changed the size of the error even with the same transfer probability.",simsrc,ft+' and blobs, naive and scattered',1)
        add(f"Using the first clone in each tissue for both tests, the naive rejection rate was {rate(sim('first'))}. Ranking it among clones grown by the same rule gave {rate(sim('geometry'))}. The paired reduction was {100*sim('paired_difference').rate:.1f} percentage points. At a true increase of {design['effects'][1]:.0%}, detection by the growth-matched test reached {rate(sim('geometry',.1))} in regional tissue and {rate(sim('geometry',.1,'blobs'))} with islands. Knowledge of the growth law makes this a favourable calibration experiment.",simsrc,ft+' first, geometry, paired_difference, effects 0 and 0.1',1)
        fig(1,f"Null labels on a periodic lattice. Grey cells are stroma. The maps show a compact and a scattered label in the same tissue and epithelial marker counts after transfer. Heatmaps use {design['m']} placements in each of {design['n']} independent tissues per architecture. Markers with no transfer have constant zero counts. Lines show the enriched score by clone size. Bars resample tissues, with a single target per tissue for the growth-matched test.",simsrc+'|E0/tables/map.tsv|design.json','Full simulation grid, first regional tissue')

    geometry = gates[1].get('inputs',[])
    spill = table('E2/tables/spillover.tsv')
    if len(valid):
        add('### Which tissues inform the comparison?')
        add(f"Of {len(adm)} candidate collections, {len(valid)} passed the admission checks. They contained {pd.to_numeric(valid.sections).sum():,} section records and {pd.to_numeric(valid.eligible).sum():,} eligible observations. These totals count sections and cells or spots, including repeated sampling of biological specimens. They do not measure independent biological replication.",'admission.tsv','admitted and admitted_with_flags')
    if geometry:
        add(' '.join(f"{names.get(r['dataset'],r['dataset'])} contributed {r['clones']:,} qualifying clone records in {r['sections']} sections. Its median fraction of same-clone neighbours was {r['median']:.3f} ({r['lo']:.3f}–{r['hi']:.3f})." for r in geometry)+
            f" The compactness hypothesis was {v['H1'].replace('_',' ')}."+
            (' This was borderline because the interval overlaps a decision threshold.' if gates[1]['borderline'] else ''),'gates/G1.json','inputs, all primary rows',2)
    strata = table('E1/tables/geometry_strata.tsv')
    if len(strata):
        pooled = strata.query('dataset=="D2" and graph=="released" and confidence=="all"')
        alt = strata.query('dataset=="D2" and graph=="knn6" and confidence=="all" and group=="pooled"')
        if len(pooled)==3 and len(alt):
            tumour = pooled[pooled.group=='seeded tumour'].iloc[0]
            clade = pooled[pooled.group=='tree clade'].iloc[0]
            add(f"Label definition mattered. Across {clade.samples} mice, the {clade.observations} tree clades had a median same-label fraction of {clade['median']:.1%} ({clade.lo:.1%}–{clade.hi:.1%}). The {tumour.observations} whole-tumour records had a median of {tumour['median']:.1%} ({tumour.lo:.1%}–{tumour.hi:.1%}). Their median sizes were {clade.median_size:,.1f} and {tumour.median_size:,.0f} members, respectively. These descriptive contrasts confound lineage definition with group size. The pooled median was {alt.iloc[0]['median']:.1%} using the alternative neighbour graph.",'E1/tables/geometry_strata.tsv','D2 all labels, released and knn6','Extended geometry')
            add('![Neighbour sharing as a function of size](../results/E1/figures/geometry_by_size.png)')
            add('**Extended geometry.** Points are observed labels. Distinct clades can be nested and repeated sections can sample the same tumour. The denominator includes neighbours outside the eligible population.','E1/tables/geometry_by_size.tsv','all rows','Extended geometry')
    if len(spill):
        released = spill.loc[spill.segmentation=='released']
        add('Median fractions of counts assigned to foreign markers were '+
            ', '.join(f"{pd.to_numeric(g.foreign_share).median():.4%} in {names.get(ds,ds)} ({len(g)} sections)" for ds,g in released.groupby('dataset'))+'.'+
            ' The slope against neighbouring counts is descriptive. It cannot distinguish molecule transfer from biological co-expression or errors in cell labels.','E2/tables/spillover.tsv','released by dataset',2)
        paired = table('E2/tables/nuclear_pairs.tsv')
        if len(paired):
            pairs = paired.query('dataset=="S1"')
            if len(pairs):
                rho = pairs[pairs.feature=='effective_rho'].iloc[0]
                share = pairs[pairs.feature=='foreign_share'].iloc[0]
                add(f"Restricting lung measurements to nuclear transcripts reduced the neighbour-count slope in {rho.lower} of {rho.sections} sections. The mean paired change was {rho.mean_difference:.3f} ({rho.lo:.3f} to {rho.hi:.3f}). Yet the foreign fraction decreased in only {share.lower} of those sections. Its mean paired change was {100*share.mean_difference:.3f} percentage points ({100*share.lo:.3f} to {100*share.hi:.3f}). The restriction also changes detection depth and the relative abundance of nuclear RNA.",'E2/tables/nuclear_pairs.tsv','S1 by feature, descriptive paired section bootstrap',2)
    if geometry or len(spill):
        fig(2,f"Clonal neighbourhoods and foreign signals. Clustering uses {sum(s['clones'] for s in geometry):,} clone records meeting the size criterion. The expression analysis uses {len(spill)} section-by-segmentation records. Marker fractions are stratified by contact with other cell types. Intervals for pooled curves resample sections.",'gates/G1.json|E2/tables/spillover.tsv' if len(spill) else 'gates/G1.json','primary geometry and foreign marker rows')
    check = table('E3/tables/instrument_check.tsv')
    if len(check):
        add('### Null labels on observed tissue')
        if v['H1']=='refuted':
            add('We interpret the growth-model placements as hypothetical compact clones. The primary generator instead transported measured shapes onto eligible tissue. Its results are conditional on finding an acceptable location.','gates/G1.json','branch and compactness',3)
        add(f"Of {len(check)} section–test combinations, {int(check.passed.sum())} met the scattered-label calibration criterion. We excluded the others. This screen conditions the benchmark on acceptable performance under dispersed labels. It cannot certify performance for a compact clone.",'E3/tables/instrument_check.tsv','all rows',3)
    placement = table('E3/tables/placement_coverage.tsv')
    if len(placement):
        area = placement[(placement.generator==gates[2]['generator'])&
                         (placement['size']>=design['rules']['min_size'])]
        if len(area):
            per_section = area.groupby(['dataset','section_id']).placed.sum()
            add(f"Across the primary size range, {int((per_section>0).sum())} of {len(per_section)} scheduled sections admitted a placement. "+
                ' '.join(f"At size {size:,}, {group.placed.sum():,} of {group.planned.sum():,} requested labels were placed ({group.placed.sum()/group.planned.sum():.1%})." for size,group in area.groupby('size'))+
                ' The pooled analysis gives more weight to sections where more placements succeeded and to panels with more testable endpoints. A missing placement contributed neither a rejection nor a negative result.',
                'E3/tables/placement_coverage.tsv|design.json','primary generator and size window, by size and section',3)
    if primary:
        src = 'gates/G2.json'
        add('We asked how often a clone comparison rejected the null at locations chosen without using expression. Foreign markers are genes expected to be expressed predominantly by other cell types. We tested them individually and as sums grouped by their likely source cell type. The decision rule uses the larger of the two rejection rates on each platform.','design.json|gates/G2.json','primary endpoint definition',3)
        for r in primary:
            label = dict(score='summed markers',foreign='individual foreign markers',high='high-autocorrelation genes').get(r['gene_class'],r['gene_class'])
            alt = [c for c in r['candidates'] if c['gene_class']!=r['gene_class']]
            add(f"On {r['platform']}, tests of {label} rejected the null in {r['rejections']:,} of {r['tests']:,} comparisons across {r['sections']} sections, a rate of {rate(r)}."+
                (f" For individual markers the rate was {rate(alt[0])}." if alt and alt[0]['gene_class']=='foreign' else '')+
                (' The interval resamples labels within the available tissue and cannot describe differences across donors.' if r['unit']=='clone' else ' The interval resamples sections.')+
                (' This estimate was borderline under the prespecified rule.' if r['borderline'] else ''),src,r['platform']+' released',3)
        add(f"The prespecified cross-platform test of miscalibration was {v['H2'].replace('_',' ')}. These are rejection frequencies among gene–label pairs, which can reuse cells and genes. The number of independent tissue samples is much smaller.",src,'H2 and primary rows',3)
        if primary and all(r['gene_class']=='score' for r in primary):
            single = [c for r in primary for c in r['candidates'] if c['gene_class']=='foreign']
            if len(single)==len(primary) and all(c['rate']<design['rules']['inflation'] for c in single):
                add('The cross-platform result depends on aggregation. Individual-marker rejection remained below the prespecified inflation threshold on every evaluable platform. The sets are also different because markers too sparse for an individual test can contribute to a sum.',src,'both candidate endpoints by platform',3)
        if len(placement):
            tags = area[area.platform=='Slide-tags']
            if len(tags) and tags.placed.sum() and tags[tags['size']==tags['size'].max()].placed.sum()==0:
                add(f"Slide-tags contributed {tags.placed.sum():,} of {tags.planned.sum():,} scheduled placements in this size range. No transferred label of size {tags['size'].max():,} could be placed. The high rate on this platform therefore describes a restricted set of smaller groups.",'E3/tables/placement_coverage.tsv','Slide-tags, primary generator and size window',3)
        if geometry:
            recs = pd.read_parquet(base/'E1/tables/clone_geometry.parquet',columns=['dataset','sample_id','section_id'])
            matching = {k['section_id'] for r in primary for k in r['exact_strata'] if k['dataset']=='D2'}
            mice = recs[(recs.dataset=='D2')&recs.section_id.isin(matching)].sample_id.nunique()
            if mice and matching:
                add(f"The primary PEtracer measurements came from {len(matching)} sections of {mice} mouse"+('s' if mice>1 else '')+'. These tissues were part of the same collection that supplied the shape templates.','gates/G2.json|E1/tables/clone_geometry.parquet','unique D2 sample IDs on the primary strata',3)
        if (base/'E3/figures/primary_endpoints.png').exists():
            add('![Rejection of summed and individual marker tests](../results/E3/figures/primary_endpoints.png)')
            add('**Extended endpoints.** A test pairs a null placement with a gene or summed marker set. The solid symbols identify the larger rate used for each platform. Circles show section intervals and diamonds show conditional intervals across placements. Intervals describe each endpoint separately and do not account for choosing the larger rate.','E3/tables/primary_endpoints.tsv','all released candidate rates','Extended endpoints')
        paired_shapes = table('E3/tables/matched_geometries.tsv')
        if len(paired_shapes):
            common = paired_shapes[paired_shapes.alternative=='scattered']
            if len(common):
                add('As a descriptive check, we held the selected endpoint fixed and compared the two geometries only at shared section–size combinations. We averaged across sizes within each section and then across sections. '+
                    ' '.join(f"On {r.platform}, rejection was {r.primary:.1%} for the primary geometry and {r.other:.1%} for scattered labels ({r.sections} sections)." for r in common.itertuples())+
                    ' These estimates use different weights from the pooled decision rule.','E3/tables/matched_geometries.tsv','scattered comparison, endpoints chosen by G2',3)
    elif len(valid):
        add('The primary cross-platform endpoint could not be estimated. Missing combinations cannot be interpreted as zero false discoveries.',oper,'H2')
    if len(tested):
        shown = tested[(tested.generator==gates[2]['generator'])&(tested['size']>=100)]
        discoveries = table('E3/tables/discoveries.tsv')
        if len(discoveries):
            number = discoveries.any_call.sum()
            denominator = discoveries.masks.sum()
            add(f"With Benjamini–Hochberg adjustment across individual genes, {number:,} of {denominator:,} primary placements ({number/denominator:.1%}) had any discovery. Across platforms the median number per label ranged from {discoveries['median'].min():g} to {discoveries['median'].max():g}. This analysis includes panels that lacked identifiable foreign genes.",'E3/tables/discoveries.tsv','pooled counts of masks with at least one discovery, range of medians',3)
            if discoveries.significant.sum()>0:
                below,total = discoveries.lower.sum(),discoveries.significant.sum()
                add(f"Of {total:,} nominally significant foreign gene comparisons, {below:,} ({below/total:.1%}) had lower mean expression inside the label. Summed scores and adjusted discoveries are excluded from this direction count.",'E3/tables/discoveries.tsv','lower and significant, sum over all platforms',3)
        interactions = table('E3/tables/interactions.parquet')
        if len(interactions):
            lr = interactions[(interactions.state=='released')&(interactions.generator==gates[2]['generator'])&
                (interactions['size']>=design['rules']['min_size'])&(interactions.tested>0)]
            if len(lr):
                add('Interaction testing was possible only for a subset of placements. '+
                    ' '.join(f"On {p}, {x.calls.sum():,} of {x.tested.sum():,} ligand–receptor tests met the nominal threshold in {x.section_id.nunique()} section"+('s' if x.section_id.nunique()>1 else '')+'.' for p,x in lr.groupby('platform'))+
                    ' These totals include repeated neighbours and molecular pairs. The random label removes a lineage interpretation but preserves actual tissue interactions.','E3/tables/interactions.parquet','released primary generator and sizes, tested pairs and calls by platform',3)
        fig(3,f"Null tests for {len(shown):,} primary mask placements on {len(shown[['dataset','section_id']].drop_duplicates())} sections. Heatmaps give rejection percentages for each admitted test. Dashes indicate missing values. Discovery counts use an inverse hyperbolic sine scale and adjust across individual genes. Quantile curves average section and size summaries. The size and contact panels pool gene classes using the primary test within each section. Contact is the fraction of immediate neighbours with the same label, averaged over members.",'E3/tables/masks.parquet|E3/tables/fpr.parquet','primary generator and size window')
    contrasts = inputs.get('mechanism',[])
    if contrasts:
        add('### What can be attributed to misassignment?')
        for c in contrasts:
            add(f"The contrast {c['contrast']} was {100*c['difference']:.2f} percentage points (95% interval {100*c['lo']:.2f} to {100*c['hi']:.2f}) across {c['n_sections']} sections."+
                (' The contrast was borderline because the interval included zero.' if c['borderline'] else ''),'gates/G2.json',c['contrast'],4)
        add('The mechanism hypothesis was '+v['H3'].replace('_',' ')+'. The foreign-gene contrast can also reflect baseline abundance and spatial structure.','gates/G2.json','H3',4)
        if len(adm) and 'flags' in adm and 'unpaired_tumours' in ' '.join(adm['flags'].astype(str)):
            add('The intended comparison of Slide-tags with Slide-seq required a verified match between tumours. The public puck identifiers did not establish that match. An unpaired difference between technologies could confound assay, tissue and tumour identity.','admission.tsv','D4 flags',4)
        for r in inputs.get('platforms',[]):
            if r['state']=='nuclear':
                add(f"On {r['platform']}, the larger rejection rate with nucleus-only counts was {rate(r)} for {r['gene_class']} tests. "+
                    ('The available correction did not satisfy the cross-platform criterion.' if flags['corrections_sufficient'] is False else 'Correction adequacy was assessed separately from the paired comparison.'),'gates/G2.json','nuclear candidate rates and corrections_sufficient',4)
        if (base/other_bib).is_file() and any(r['platform']=='Slide-tags' for r in primary):
            add('Slide-tags profiles dissociated nuclei after spatial tagging (Russell et al.). Elevated summed-score rejection there weakens a simple explanation based solely on misassignment at imaged cell boundaries. Differences in tissue and marker panels still limit comparison with imaging assays.',other_bib+'|gates/G2.json','Russell and Slide-tags released score',4)
            cited.add('Russell')
        sensitivity = table('E3/tables/paired_sensitivity.tsv')
        if len(sensitivity):
            extra = sensitivity[sensitivity.contrast.isin(['foreign minus outer thirds','released minus nuclear, foreign','released minus nuclear, score'])]
            if len(extra):
                add('In supplementary analyses we restricted the comparison to prespecified gene classes. '+
                    ' '.join(f"For {r.contrast}, the paired difference was {100*r.difference:.2f} percentage points ({100*r.lo:.2f} to {100*r.hi:.2f}) across {r.sections} sections." for r in extra.itertuples())+
                    ' These exploratory contrasts do not enter the decision rule.','E3/tables/paired_sensitivity.tsv','outer thirds, foreign and score contrasts',4)
        if figures[4]:
            z=table('E3/tables/Fig4.tsv')
            pairs = ', '.join(f"{name.lower()} in {len(g)} sections" for name,g in z.groupby('contrast',sort=False))
            fig(4,f"Matched contrasts for {pairs}. Each line joins section means for the same placements. The gene comparison pools all intrinsic strata. The measurement comparison pools individual genes and their derived scores. The dashed line marks nominal rejection.",'E3/tables/Fig4.tsv','section pairs by contrast')
    if selection:
        add('### Calibration, applicability and detection')
        evidence = selection['rows']
        add('For each synthetic label we compared expression with random sets of cells, simulated growth, rigidly moved copies of the label, reflected translations and local matched controls. This comparison used individual genes across the filtered panel. Each method had to work across tissues and under changes to the generation or measurement of labels.','gates/G3.json|design.json','design and quality',5)
        methods = {'N0':'Unrestricted scrambling','N1':'Regrowth','N2':'Rigid relocation','N3':'Reflected shifts','N4':'Matched controls'}
        for method in ['N0','N1','N2','N3','N4']:
            rates = [r for r in evidence if r['null']==method and r['scenario']=='base' and 'rate' in r]
            if rates:
                total = sum(r['expected'] for r in evidence if r['null']==method and r['scenario']=='base')
                used = sum(r['evaluable'] for r in rates)
                low,high = min(r['rate'] for r in rates),max(r['rate'] for r in rates)
                power = selection['power20'].get(method)
                suffix = (f" At size {selection['power_condition']['size']}, detection of a {selection['power_condition']['effect']:.0%} spike was {power:.1%}." if power is not None else '')
                add(f"{methods[method]} ({method}) covered {used:,} of {total:,} base placements. Rejection across the {len(rates)} evaluable platforms ranged from {low:.1%} to {high:.1%}."+suffix,'E4/tables/selection.json',method+' base and power20',5)
        interval = selection.get('approximate',[0,1])
        cold = [r for r in evidence if r.get('complete') and r.get('rate',1)<interval[0] and r['null']!='N0']
        if cold:
            offenders = sorted({r['null'] for r in cold})
            add(f"Even among fully observed combinations of platform and scenario, {', '.join(offenders)} each fell below the {interval[0]:.0%} lower bound for approximate calibration. The problem was often too few rejections. A low detection rate can reflect conservatism, whereas apparent sensitivity to a spike can include false positives already present without the spike.",'E4/tables/selection.json','complete rows below the approximate band',5)
        if selection.get('borderline'):
            add('There were borderline calibration estimates whose intervals crossed prespecified boundaries. The decision used point estimates and required complete coverage.','gates/G3.json','borderline',5)
        quality = selection.get('evaluated_candidates')
        if quality==[]:
            add('No candidate had complete evidence for the entire grid. The protocol therefore classifies the remedy hypothesis as refuted. This verdict concerns coverage and calibration together. It cannot establish miscalibration in settings where the test was infeasible.','gates/G3.json','evaluated_candidates, H4',5)
        else:
            add(f"The hypothesis that a method met the calibration requirements was {v['H4'].replace('_',' ')}.",'gates/G3.json','H4',5)
        if not gates[4].get('inputs',{}).get('retention'):
            add('Neither real positive control met the eligibility criteria. The xenograft reference did not establish separate expression profiles for both lines, and the perturbation sections had too few eligible spots. Power estimates therefore refer to injected counts only.','gates/G4.json|admission.tsv','retention, D5 and D6',5)
        resolution = table('E4/tables/draw_sensitivity.tsv')
        if len(resolution):
            common = resolution[(resolution.scope=='platform') & (resolution.alpha==design['alpha']) & (resolution.matched>0)]
            if len(common):
                delta = pd.to_numeric(common.difference)
                add(f"Extending each reference distribution from {design['draws']} to {design['resolution']['extended_draws']} draws changed the rejection rate by {100*delta.min():.2f} to {100*delta.max():.2f} percentage points across {len(common)} evaluable method–platform combinations. We compared the same labels at both resolutions, conditional on successful evaluation and exact agreement of the original draws with their archived counts.",'E4/tables/draw_sensitivity.tsv|design.json','platform, nominal level, matched rows',5)
        fig(5,f"Calibration on {tested.section_id.nunique()} sections, conditional on successful placements. In panel B the columns show the base grid, dispersed growth, transferred shapes, boundary swaps and changed cell-type eligibility. Numbers indicate scheduled labels. Missing symbols denote unavailable estimates. Shading indicates the calibration band and bars show bootstrap intervals. Power includes overlap between reference and target labels.",'E3/tables/masks.parquet|E4/tables/selection.json','base and perturbation rows')
        marker_rates = table('E4/tables/score_rates.tsv')
        if len(marker_rates):
            moved = marker_rates[marker_rates.method=='N2']
            if len(moved):
                add('The individual-gene calibration grid leaves open how well relocation works for the summed markers that drove the primary result. We therefore applied the same draws to the summed markers in a separate exploratory analysis. '+
                    ' '.join((f"On {r.platform}, rigid relocation rejected {rate(r._asdict())} on {r.matched:,} of {r.attempts:,} eligible placements with usable reference draws." if r.matched else
                        f"On {r.platform}, none of the {r.attempts:,} placements yielded a usable relocation comparison.")
                        for r in moved.itertuples())+' These conditional rates cannot certify a method for labels it could not move.','E4/tables/score_rates.tsv','conditional on matched 199 and 399 draws, N2','Extended scores')
            add('![Conditional rejection rates for summed markers](../results/E4/figures/score_rates.png)')
            add('**Extended scores.** Each denominator counts original transferred labels in sections contributing to the primary endpoint. Each numerator counts labels evaluable at both resolutions. Rejection rates use the original draw count. Circles resample sections and diamonds resample labels. The unrestricted comparator ranks raw sums against scrambled labels. The main benchmark also allowed a rank-sum test, so its estimates can differ.','E4/tables/score_rates.tsv|E4/tables/score_sensitivity_panels.tsv','per-method and platform estimates and panels','Extended scores')
    fidelity = table('E5/tables/fidelity.tsv')
    if len(fidelity):
        add('### Published analyses' if v['H5']=='supported' else '### Supplementary re-analysis')
        calls = table('E5/tables/calls.parquet')
        if len(calls):
            analysis = calls[calls.primary & (calls.study=='D2')]
            original = analysis[analysis.original_call]
            first = fidelity.iloc[0]
            if len(analysis):
                add(f"PEtracer contributed {first.lineage_cells:,} lineage-labelled cells in {first.sections} sections from the expanded tumour. The local comparison formed {first.matched_pairs:,} disjoint pairs. Of {len(analysis)} genes, the unrestricted analysis called {len(original)}. Among those, {int(original.selected_call.sum())} retained support after local swaps. "+
                    ('The remaining calls were not supported by this analysis under a geometry-preserving null. ' if len(original)>original.selected_call.sum() else '')+
                    'This exploratory result does not adjudicate experimental evidence or establish that a published result is incorrect.','E5/tables/calls.parquet|E5/tables/fidelity.tsv','D2 primary tests',6)
                targets = analysis[analysis.gene.isin(['Cldn4','Fgf1','Fgfbp1'])]
                if len(targets):
                    add('Lineage and spatial Moran coefficients, respectively, were '+', '.join(
                        f"{r.reproduced_statistic:.3f} and {r.spatial_statistic:.3f} for {r.gene}" for r in targets.itertuples())+'.','E5/tables/calls.parquet','fidelity target genes',6)
                audit = table('E5/tables/source_sensitivity.tsv')
                if len(audit):
                    target = audit[audit.gene.isin(['Cldn4','Fgf1','Fgfbp1'])]
                    row = target.iloc[0]
                    add(('The expected lineage ordering was reproduced, but the spatial ordering was not. ' if row.lineage_rank_pass and not row.protocol_spatial_rank_pass else '')+
                        'The prespecified comparison used only malignant cells in the spatial graph. The source code filters by tumour identifier, which can retain cells outside that population. An exploratory reconstruction using the broader population included '+
                        f"{row.spatial_cells:,} spatially connected cells. Spatial coefficients were "+
                        ', '.join(f"{r.source_spatial_i:.3f} for {r.gene}" for r in target.itertuples())+
                        ('. This recovered the expected spatial ordering.' if row.spatial_rank_pass else '. The expected spatial ordering was still absent.')+
                        ' The source reconstruction does not replace the prespecified analysis or establish exact agreement with the published software.','E5/tables/source_sensitivity.tsv|E5/tables/source_audit.tsv','three target genes and population definition',6)
                restricted = calls[(~calls.primary)&(calls.study=='D2')]
                if len(restricted):
                    alternate = restricted[restricted.original_call]
                    add(f"Restricting to the upper half of observed site coverage yielded {len(alternate)} unrestricted calls, of which {int(alternate.selected_call.sum())} retained support with paired swaps. A local permutation can remove variation of interest when ancestry and location are tightly associated.",'E5/tables/calls.parquet','D2 upper_site_coverage',6)
                fig(6,f"Lineage autocorrelation in the expanded PEtracer tumour. Each row represents a gene passing the original permutation analysis ({len(original)} genes). Points compare adjusted p-values for the same statistic. The dashed line marks the decision level. The permutation analysis is distinct from the analytic approximation in the source code.",'E5/tables/calls.parquet','D2 primary original calls')
        add(' '.join(f"{r.study} "+('passed' if r.fidelity=='ok' else 'failed')+' the fidelity check.' for r in fidelity.itertuples())+
            (' No candidate qualified in the calibration experiment.' if not selected else '')+
            f" The hypothesis concerning changes to published calls was {v['H5'].replace('_',' ')}.",'E5/tables/fidelity.tsv|gates/G4.json','fidelity and H5',6)
        for c in changes:
            add(f"Of {c['calls']} reproduced calls in {c['study']}, {c['fraction']:.1%} were not supported by this analysis under a geometry-preserving null. Independent validation remains informative.",'gates/G4.json',c['study'],6)
    add('## Discussion')
    if v['H2']=='supported' and v['H3']=='inconclusive':
        add('Transferring observed shapes produced evidence of a lineage association even though the labels were assigned without using expression. The contrast with scattered labels on the same sections points to the distribution of locations as a consequential part of the test. The opposite signs of the gene-class and measurement comparisons limit stronger claims about the source of the signal.','gates/G2.json|E3/tables/matched_geometries.tsv','H2 and H3, matched scattered controls')
        add('Raw sums depend on total detected RNA, the number of markers in each set and the covariance between them. Neighbouring cells can share capture efficiency and cellular composition. Restricting measurements to nuclei changes depth and RNA composition as well as boundary exposure. A smaller rejection rate after this restriction does not isolate a causal effect of transcript assignment.')
    if selection and not selected:
        add('Calibration has an applicability condition. A reference distribution constructed only for shapes that are easy to move can look well calibrated on that subset. The failures are scientifically relevant because an irregular or tightly bounded tumour may be precisely where a restricted comparison is needed. A defensible analysis should state which placements were feasible and how the result changes when the set of eligible cells changes.','E4/tables/selection.json','qualification and coverage')
    if v['H1']=='refuted':
        add('The compact patches used in the simulation poorly represented the typical observed clade. This limits the external validity of the largest simulated rejection rates. A low same-label fraction can coexist with clustering on a larger scale. A lineage spread across a tumour region can encounter a distinct microenvironment even when most immediate neighbours belong to other lineages.','gates/G1.json','observed compactness',2)
    if len(check):
        res = design['resolution']
        add(f"Discrete p-values complicate interpretation of adjusted discoveries. With the chosen Monte Carlo resolution, the two-sided mean test cannot attain a p-value below {res['t2_floor']:g}. The range test cannot cross its original strict Bonferroni threshold with {res['t3_first_unreachable']} or more genes. Marginal calibration and adjusted discovery counts answer different questions.",'design.json|E3/tables/instrument_check.tsv','resolution and T3 shuffles')
    add('The scattered-label control asks whether randomly selected cells are unusual. A compact lineage samples a different distribution of neighbourhoods. When counts vary over space, a test based on arbitrary cells can have a narrower reference distribution than a test based on equally clustered cells. Summing markers can amplify this difference by reducing the contribution of independent counting noise.')
    add('The distinction matters for interpretation of SpaceBar and PEtracer. A scrambled-label score and a phylogenetic autocorrelation describe different statistics. A rejection frequency for a single synthetic group cannot be directly substituted for either published error rate. The local comparison in SpaceBar illustrates how to check for a shared neighbourhood. Mitchel et al. address contamination at the molecule level, whereas smiDE models expression dependence. Neither operation creates independent observations of the same lineage at different locations.',bib,'Kinsler, Koblan, Mitchel, Vasconcelos')
    add('The practical question is which counterfactual locations are credible. A relabelled patch may land in a biologically inaccessible compartment. A tightly matched comparison can instead discard nearly every cell in the patch interior. Both procedures change the population being compared. We recommend reporting match coverage, an empirical null and sensitivity to the size of the clone together.')
    add(limitations)

    add('## Methods')
    cfg = design['config']
    toy = design['lattice']
    a, admission, e2, e4 = (cfg[k] for k in ('analysis','admission','e2','e4'))
    measurement, screen, rules = (design[k] for k in ('measurement','screen','rules'))

    def numbers(values):
        return ', '.join(f'{v:,}' for v in values)

    def percentages(values):
        return ', '.join(f'{v:.0%}' for v in values)

    def band(bounds):
        return f'{bounds[0]:.0%}–{bounds[1]:.0%}'

    add(f"An autonomous AI agent planned implementation details and executed the study under SPACECLONES "
        f"protocol version {design['protocol']}. The protocol fixed the decision rules before real-data results. "
        f"The master seed was {design['seed']}. Deterministic substreams use the section, experiment and condition "
        f"identifiers. The lattice simulation used seed {design['toy_seed']}.",
        'design.json','protocol, seed, toy_seed')
    add('### Lattice benchmark')
    add(f"We simulated {design['n']} tissues per architecture on a periodic {toy['height']} × {design['width']} "
        f"grid. Islands occupied the upper {toy['stroma_fraction']:.0%} of a Gaussian-smoothed white noise field "
        f"(standard deviation {toy['island_sigma']} cells). For regional tissue we smoothed at "
        f"{toy['regional_sigma']} cells, standardized the field and set the stromal probability to "
        f"{toy['regional_intercept']:.2f} plus {toy['regional_slope']:.2f} times the field, clipped to "
        f"{toy['regional_clip'][0]:.2f}–{toy['regional_clip'][1]:.2f}. Poisson means per gene were "
        f"{toy['stroma_mean']} in stroma and either {toy['epithelial_means'][0]} or {toy['epithelial_means'][1]} "
        f"in epithelium. We summed independent genes (set sizes {numbers(toy['gene_counts'])}). At each fixed "
        f"transfer probability ({percentages(toy['transfers'])}), molecules moved independently to uniformly "
        f"chosen destinations among the {toy['neighbours']} cardinal neighbours.",
        'design.json','n, width, lattice',1)
    add(f"We retained tissues whose largest epithelial component had at least {toy['min_component']} cells. "
        f"Founders were sampled uniformly from this component with replacement. All founders in a tissue shared "
        f"independent exponential edge times with mean {toy['passage_mean']}. First arrivals defined nested clones "
        f"of sizes {numbers(design['sizes'])}. A normal approximation to sampling without replacement compared "
        f"the clone mean with the remaining epithelium. Random priorities generated size-matched scattered "
        f"labels. For growth-matched tests we ranked the first clone among all {design['m']} placements, "
        f"doubling the smaller inclusive tail and capping the result at unity. For power we added independent "
        f"Poisson counts to the first clone of {design['size']} cells. The increments averaged "
        f"{percentages(design['effects'])} of the baseline epithelial expectation for the {design['signal']}-gene "
        f"enriched score, before transfer at {design['rho']:.0%}. We bootstrapped complete tissues, keeping "
        f"placements together and methods paired.",
        'design.json','lattice, sizes, size, signal, m, effects, rho',1)
    if len(adm):
        add('### Data admission and measurement')
        add(f"We required open processed counts, spatial positions convertible to micrometres, section identifiers "
            f"and at least {measurement['min_eligible']:,} eligible cells or spots in a section. We retained depositor "
            f"annotations where possible. For label transfer we scaled each shared-gene library to "
            f"{admission['transfer_log1p_shared_library']:,}, applied the log of one plus the count and selected the "
            f"reference type centroid with the highest Pearson correlation. Correlations below "
            f"{admission['transfer_min_correlation']} left cells unassigned. We chose malignant cells, epithelial "
            f"cells or the most frequent type in that order. Untyped sections contributed only where type was "
            f"unnecessary. The null-label benchmark used raw counts, excluding individual genes with no variance "
            f"or detected in fewer than {a['min_nonzero_eligible']} eligible cells on the released matrix.",
            'design.json|admission.tsv','measurement.min_eligible, config.admission, config.analysis, admitted rows')
    if geometry or len(spill) or len(check):
        add(f"We discarded Delaunay edges longer than {a['max_edge_median_nn']} times the median nearest-neighbour "
            f"distance.",'design.json','config.analysis.max_edge_median_nn')
    if geometry:
        add(f"The sensitivity graph symmetrized links to the {a['knn']} nearest neighbours. For labels "
            f"of at least {measurement['min_clone']} members, we averaged the within-label neighbour fraction over "
            f"members with positive degree, retaining all neighbours in the denominator. We recorded heterotypic "
            f"contact, connected components, radius of gyration relative to an equal-density disc and a join count "
            f"standardized against fixed-size random labelling of eligible cells. We estimated local density as "
            f"{a['geometry']['density_numerator']} divided by the disc area enclosing the nearest "
            f"{a['geometry']['reference_radius_neighbor']} neighbours.",
            'design.json','config.analysis, config.analysis.geometry, measurement.min_clone')
        if any(s['dataset']=='D2' for s in geometry):
            add(f"For PEtracer we considered seeded tumours and tree depths with median clade sizes nearest "
                f"{numbers(measurement['clade_targets'])} cells. Duplicate memberships within a section counted "
                f"once in the primary summaries.",'design.json|gates/G1.json','measurement.clade_targets, D2')
    if len(spill):
        lower, upper = e2['mean_ratio_sensitivity']
        if 'D2' in set(valid.dataset):
            add(f"PEtracer required at least {measurement['d2_reference_types']} non-malignant types with "
                f"at least {measurement['d2_reference_min']} cells each for an external reference to qualify.",
                'design.json|admission.tsv','measurement.d2_reference_types, measurement.d2_reference_min, D2')
        add(f"A gene was foreign if its mean in the eligible reference type was below {a['foreign_ratio']:.0%} "
            f"of the maximum across other types and fewer than {a['foreign_detection']:.0%} of eligible reference "
            f"cells expressed it. We varied the mean cutoff to {lower:.1%} and {upper:.0%}. We assigned each marker "
            f"to the type with highest mean expression and summed its full marker set to form a score. When no "
            f"suitable dissociated reference was available, the reference used cells surrounded by their own type "
            f"out to {e2['interior_steps']} graph steps. We grouped cells into {e2['bins']} bins of heterotypic "
            f"contact and resampled sections for pooled curves. We regressed each cell’s foreign count on summed "
            f"adjacent foreign counts with an intercept. This slope does not identify a transfer probability.",
            'design.json','config.analysis.foreign_ratio, config.analysis.foreign_detection, config.e2')
        if (spill.segmentation=='nuclear').any():
            add(f"For the Xenium nuclear arm we retained transcripts assigned to a matrix cell, overlapping "
                f"the nucleus and passing a minimum quality value of {admission['xenium_transcript_min_qv']}. "
                f"Cell identities and the reference marker sets remained fixed.",
                'design.json|E2/tables/spillover.tsv','config.admission.xenium_transcript_min_qv, nuclear rows')
    if len(check):
        add('### Null labels and calibration')
        schedule = screen.get('schedule')
        if schedule:
            add(f"Timing the first usable section selected {schedule['level']}, targeting up to "
                f"{schedule['max_sections']} sections per {schedule['grouping']} and {schedule['masks']} labels "
                f"per section, generator and size ({numbers(schedule['sizes'])} cells). We sampled scattered "
                f"labels uniformly without replacement. For first-passage growth, we sampled founders uniformly "
                f"among eligible cells in components large enough to hold the clone. Each clone used fresh "
                f"exponential edge times. Where scheduled, we attempted local replacement of each member with "
                f"probability {screen['dispersed'][0]:.0%} or {screen['dispersed'][1]:.0%}, sampling unused eligible cells within "
                f"{a['dispersion_radius_median_nn']} times the median eligible nearest-neighbour distance.",
                'E3/tables/scale.json|design.json','level, screen.schedule, screen.dispersed, config.analysis')
            if not flags.get('synthetic_shapes_only'):
                add(f"For each transplant we sampled uniformly among the smallest available templates at least "
                    f"as large as the target and subsampled excess members at random. After a uniform rotation "
                    f"and translation to a random eligible anchor, we assigned points to nearest unused eligible "
                    f"cells. We rejected placements when more than {screen['max_far_fraction']:.0%} of distances "
                    f"exceeded {screen['far_distance_multiplier']} times the median eligible nearest-neighbour "
                    f"distance. We allowed up to {a['transplant_attempts']} attempts for each of up to "
                    f"{cfg['benchmark']['transplant_retry_templates']} template draws per label. This conditions "
                    f"the comparison on tissue regions where the template fits.",
                    'design.json','config.benchmark, config.analysis.transplant_attempts, screen')
        add(f"We screened each method on {screen['clones']} scattered labels of size {screen['size']} per "
            f"section. We retained methods with marginal rejection frequencies of {band(screen['rejection_band'])} "
            f"among individual genes in released counts at the {design['alpha']:.0%} level. T1 was a tie-corrected "
            f"rank sum. T2 compared the difference in means with {a['t2_draws']} unrestricted draws. T3 divided "
            f"the range of the clone and complement means by its average over {a['t3_shuffles']:,} scrambles. "
            f"The original call required a ratio of at least {screen['t3_ratio']} and a Bonferroni-adjusted "
            f"upper-tail probability strictly below {screen['t3_alpha']}. T4 tested positive Moran autocorrelation "
            f"on a within-clone clique without self-links. T5 used a predictive t contrast against up to "
            f"{screen['t5_max_pools']} disjoint, equally sized background pools. These synthetic pools supply "
            f"no independent biological replication. T6 fitted a quadratic coordinate trend and adjusted for "
            f"adjacent other-type expression of the same gene.",
            'design.json|E3/tables/instrument_check.tsv','screen, config.analysis, alpha, all instrument rows')
        add(f"Non-foreign genes were split into {screen['intrinsic_strata']} strata by Moran’s I on the induced "
            f"eligible graph. We estimated rejection at {design['alpha']:.0%} and {screen['strict_alpha']:.0%} "
            f"and applied Benjamini–Hochberg correction across individual genes per label. For scheduled "
            f"interaction testing (T7), LIANA’s CellPhoneDB implementation compared clone cells to adjacent "
            f"non-eligible types with at least {screen['t7_min_neighbours']} neighbours. We log-transformed "
            f"counts after scaling libraries to {screen['t7_library']:,} and used species-specific resources. "
            f"This endpoint did not enter the primary decision.",
            'design.json','screen, alpha, config.benchmark')
        add(f"Two-sided mean tests double the smaller of the inclusive tail proportions after including the "
            f"observed statistic. Labels of the same size within a section shared a reference bank. For pooled "
            f"error rates we drew {design['boot']:,} bootstrap replicates, resampling sections when at least "
            f"{screen['section_bootstrap_min']} contributed and labels otherwise. The {a['confidence']:.0%} "
            f"percentile intervals condition on the reference banks and the winning class. We did not adjust "
            f"descriptive intervals for multiplicity.",
            'design.json','config.analysis.confidence, boot, screen.section_bootstrap_min')
    if selection:
        add('### Alternative reference distributions')
        add(f"We considered unrestricted randomization (N0), regrowth (N1), rigid relocation (N2), translation "
            f"with reflection at bounding-box edges (N3) and disjoint local pairs with random sign flips (N4). "
            f"N3 shifted each mask separately. N4 greedily matched all members to unused controls within "
            f"{a['local_control_radius_median_nn']} median nearest-neighbour distances, minimizing squared "
            f"differences in standardized heterotypic contact and neighbouring foreign expression. Incomplete "
            f"matches were ineligible. Tests used {design['draws']} draws. Variogram matching (N5) was optional "
            f"and was not run.",
            'design.json|E4/tables/selection.json','draws, config.analysis, quality')
        if not selection.get('reduced'):
            add(f"The full design assessed robustness to {screen['dispersed'][0]:.0%} local dispersal, "
                f"transplantation, disjoint boundary swaps of {e4['corrupt_fraction']:.0%} of members and "
                f"altered eligibility. Where feasible we dropped the rarest eligible type if alternatives "
                f"remained and added the most frequent non-eligible type.",
                'design.json|E4/tables/selection.json','screen.dispersed, config.e4, reduced')
        add(f"For power we sampled up to {a['spike_genes']} intrinsic genes per section. Independent Poisson "
            f"increments had means of {percentages(a['power_effects'])} of the average count over each cell "
            f"and its eligible graph neighbours. We retained increments in any overlapping reference mask. "
            f"The increments themselves were never misassigned, which may overstate power.",
            'design.json','config.analysis.spike_genes, config.analysis.power_effects, config.e4')
        add('Calibration and spike-in power used the full panel of filtered individual genes. The selection rule did not test calibration of the summed markers that define a separate primary endpoint. Power is conditional on successful evaluation and can refer to different sets of labels for different methods.','design.json','config.e4.selection_endpoint and power support')
        if len(resolution):
            add('The supplemental resolution check used the primary geometry, platform, section and size combinations contributing to the cross-platform decision. With the same seeds we doubled the number of ranks available including the observed value, checking the shorter prefix against the original histograms. Differences were bootstrapped within paired observations, by section where possible. This check had no role in model selection.','E4/tables/draw_sensitivity.tsv|design.json','scope and matched eligibility')
            if len(marker_rates):
                add('We reused those draw matrices for the supplemental summed scores, including reference-defined markers below the individual-gene detection filter. The score for each source cell type was the sum of its markers across cells in the label. Two-sided empirical tests counted ties in both tails.','E4/tables/score_sensitivity.tsv|E4/tables/score_sensitivity_panels.tsv','marker panels, matched observations')
    if 'lineage_draws' in measurement:
        add('### PEtracer re-analysis')
        source_check = table('E5/tables/source_sensitivity.tsv')
        if len(source_check):
            s = source_check.iloc[0]
            add(f"The prespecified graph excluded nonmalignant cells. To check a discrepancy with the source population we reconstructed the spatial graph from the deposited {s.coordinate_key} coordinates for all cells sharing the tumour identifier. The pooled radius of {s.radius_um:g} μm yielded {s.edges:,} unordered edges, including {s.cross_section_edges:,} between different sections. We removed {s.isolates:,} isolated cell"+('s' if s.isolates!=1 else '')+
                ' and recomputed Moran coefficients on raw counts. This additional population check was conducted after the primary analysis.','E5/tables/source_sensitivity.tsv|E5/tables/source_audit.tsv','population, graph and source provenance')
        add(f"In the expanded tumour we linked cells sharing an ancestor within {measurement['lineage_days']} "
            f"days in the collapsed tree. Spatial edges joined malignant cells within "
            f"{measurement['spatial_radius_um']} μm in a section. Following the source analysis we omitted "
            f"section {measurement['excluded_section']}. We removed isolates separately for each graph. We "
            f"evaluated raw-count Moran statistics with {measurement['lineage_draws']:,} permutations, including the observation "
            f"in each upper tail and requiring a Benjamini–Hochberg adjusted probability below "
            f"{measurement['lineage_threshold']:.0%} across genes. The fidelity target was "
            f"{measurement['fidelity_target']}.",
            'E5/tables/fidelity.tsv|design.json','D2 draws, threshold, target, measurement')
        add(f"The study-specific N4 comparison matched cells of different families without replacement within "
            f"the same section and spatial radius. Greedy matching minimized the sum of squared differences "
            f"in heterotypic contact and neighbouring foreign expression, each standardized, plus squared "
            f"distance in units of the search radius. Each permutation independently exchanged expression "
            f"within pairs with probability {measurement['local_swap_probability']:.0%}, leaving unmatched "
            f"cells fixed. We repeated the lineage analysis for cells with at least median observed-site coverage.",
            'design.json|E5/tables/fidelity.tsv','measurement.local_swap_probability, study_null')
    add('### Prespecified decision rules')
    add(f"Compactness required a median within-clone neighbour fraction of at least {rules['compact']} for "
        f"labels with at least {rules['min_members']} members in {rules['datasets']} or more datasets. Medians "
        f"below {rules['diffuse']} in every evaluated imaging dataset refuted compactness. The primary error "
        f"endpoint pooled test counts for sizes of {rules['min_size']} or more on released tissue, preferring "
        f"T2 to T1 within each section. The design specified transplants when templates existed and regrowth otherwise. "
        f"The decision used the larger rate across foreign genes and scores, switching to the highest intrinsic stratum "
        f"only when foreign genes were unavailable throughout. Support required at least {rules['inflation']:.0%} "
        f"rejection on {rules['platforms']} or more platforms. Refutation required at most "
        f"{rules['acceptable']:.1%} on every evaluated platform with at least {rules['platforms']} evaluated.",
        'design.json','rules, config.benchmark.e3_primary')
    add(f"Mechanistic support required at least {rules['mechanism_support']} positive contrasts with intervals "
        f"excluding {rules['mechanism_zero']}. Planned contrasts compared foreign genes with all intrinsic "
        f"genes, released counts with each correction across all genes and scores, and Slide-seq with Slide-tags "
        f"only for matched tumours. For paired masks, rejection-rate differences were averaged within section "
        f"and sections weighted equally when at least {screen['section_bootstrap_min']} contributed. Otherwise "
        f"masks received equal weight. Corrections sufficed only if each platform reaching {rules['inflation']:.0%} had a "
        f"corrected endpoint at or below {rules['acceptable']:.1%}.",
        'design.json','rules, config.benchmark.h3_contrasts, screen.section_bootstrap_min')
    add(f"Calibration required rejection within {band(rules['calibration'])} across platforms and scheduled "
        f"perturbations. Approximate calibration allowed {band(rules['approximate'])}. Candidates needed complete "
        f"coverage. The best qualifying tier was ranked by power at size {rules['power_size']} "
        f"and a {rules['power_effect']:.0%} increment. Ties within {100*e4['ties_power_absolute']:g} percentage "
        f"points favoured earlier methods in the order {', '.join(e4['ties'])}. We flagged power below "
        f"{rules['retention']:.0%} of N0 or retention below {rules['retention']:.0%} across available real "
        f"controls. Re-analysis required successful fidelity and at least {rules['min_calls']} reproduced "
        f"calls. Loss of at least {rules['loss']:.0%} in a qualifying study supported change. Loss below "
        f"{rules['stable']:.0%} throughout refuted it. Missing endpoints were left unevaluated.",
        'design.json','rules, config.e4')
    if len(check) and (base/other_bib).is_file():
        add('The interaction analysis used LIANA (Dimitrov et al.).',other_bib,'Dimitrov')
        cited.add('Dimitrov')
    add('## Data and code availability')
    if len(adm):
        for r in adm.itertuples():
            key = source_keys.get(r.dataset)
            if key:
                cited.add(key)
            label = f"{r.dataset} · {names[r.dataset]} ({key} et al.)" if key else r.dataset
            add(f"**{label}** · {r.source.replace('; ', ', ')} · {r.status.replace('_',' ')}"+(f" ({r.reason.replace('_',' ')})" if r.reason else '')+'.',
                'admission.tsv'+('|'+catalogue if key else ''),r.dataset)
    if len(valid) and 'S1' in set(valid.dataset):
        terms = valid[valid.dataset=='S1'].iloc[0].get('licence','')
        credit = ' under '+terms[terms.index('CC BY'):] if 'CC BY' in terms else ''
        add(f'The lung reference from Dong et al. was obtained from CELLxGENE{credit}. We grouped its annotations into broad cell types and transferred labels to the spatial sections.','admission.tsv','S1')
    if len(valid) and 'S3' in set(valid.dataset):
        terms = valid[valid.dataset=='S3'].iloc[0].get('licence','')
        add(f'The processed tissue arrays from Wang et al. were obtained from the Zenodo release listed above ({terms}). We converted available matrices to section-level objects.','admission.tsv','S3')
    add('The local package contains the controller, version pins, configurations, gate decisions, figure tables and claim ledger. Raw deposits are excluded. Public availability of a deposit does not establish permission to redistribute derivatives. No submission or public data deposit was made.')
    pins = dict(s.split('==',1) for s in (base/'versions.txt').read_text().splitlines() if '==' in s)
    add('Analysis packages included '+', '.join(k+' '+pins[k] for k in ['numpy','scipy','pandas','anndata','matplotlib'] if k in pins)+'. The full environment is recorded in requirements.txt.','versions.txt','named analysis packages')
    add('## References')
    for source in [bib,other_bib]:
        for r in table(source).itertuples():
            if source==bib or r.key in cited:
                add(f"{r.author} ({r.year}). {r.title}. {r.venue}. [doi:{r.doi}](https://doi.org/{r.doi})",source,r.key)
    (dest/'MANUSCRIPT.md').write_text('\n\n'.join(parts)+'\n',encoding='utf8')
    pd.DataFrame(ledger).to_csv(dest/'claims.tsv',sep='\t',index=False)
