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
    return f"{r['rate']:.1%} (95% interval {r['lo']:.1%}–{r['hi']:.1%})"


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
    design = json.loads((base/'design.json').read_text())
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
    tested = table('E3/tables/masks.parquet') if (base/'E3/tables/masks.parquet').exists() else pd.DataFrame()
    add('# '+TITLES[direction])
    add('*Independent methods benchmark · Research draft · Human review pending*')
    add('## Abstract')
    summary = ('Descendants often occupy a common region. A clone contrast can therefore measure a shared neighbourhood even when lineage has no effect on expression. ')
    sources = [oper,'design.json']
    if len(tested):
        summary += (f"We tested {len(tested):,} synthetic labels across {tested.platform.nunique()} platforms and "
                    f"{len(tested[['dataset','section_id']].drop_duplicates())} sections using cell-level mean or rank tests. ")
        sources.append('E3/tables/masks.parquet')
    if primary:
        summary += 'At the nominal '+f"{design['alpha']:.0%} level, "+' and '.join(
            f"{r['platform']} showed {rate(r)} rejection for {r['gene_class']} endpoints" for r in primary)+'. '
        sources.append('gates/G2.json')
    elif len(focal):
        summary += f"In simulated regional tissue, the naive test rejected {rate(sim('naive'))} of compact null labels. "
        summary += "The primary real-tissue comparison could not be evaluated. "
        sources.append(simsrc)
    summary += f"The misassignment hypothesis was {v['H3'].replace('_',' ')}. "
    selected = flags.get('selected_null')
    if selected:
        summary += f"{selected} met the {flags['null_quality']} criterion. "
        if flags.get('too_conservative') is True:
            summary += 'It failed the power or retention safeguard. '
        sources.append('gates/G3.json')
    elif selection:
        summary += 'No reference distribution qualified across the required scenarios. '
        sources.append('gates/G3.json')
    if v['H5']=='supported':
        summary += f"Up to {max(r['fraction'] for r in changes):.1%} of reproduced calls lost support. "
        sources.append('gates/G4.json')
    summary += 'Check calibration on the tissue of interest and seek replication across independent regions before attributing expression differences to ancestry.'
    add(summary,'|'.join(sources),'Released primary, all included masks, simulation focal setting and gate decisions')
    add('## Introduction')
    bib = 'EL/bibliography.tsv'
    add('Cells descended from a common ancestor share a history. When they remain close together, they also encounter similar stromal cells, oxygen supply and local signals. A transcript assigned across a cell boundary gives a second route by which location can predict measured expression. The estimand here is a difference associated with lineage conditional on location. An unconstrained comparison to distant cells also includes differences between locations.')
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
        add(' '.join(f"{r['dataset']} contributed {r['clones']:,} qualifying clone records in {r['sections']} sections. Its median fraction of same-clone neighbours was {r['median']:.3f} ({r['lo']:.3f}–{r['hi']:.3f})." for r in geometry)+
            f" The compactness hypothesis was {v['H1'].replace('_',' ')}."+
            (' The interval overlaps a decision threshold.' if gates[1]['borderline'] else ''),'gates/G1.json','inputs, all primary rows',2)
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
        add(' '.join(f"{ds} had a median foreign-count fraction of {pd.to_numeric(g.foreign_share).median():.2%} across {len(g)} sections." for ds,g in released.groupby('dataset'))+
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
    if primary:
        src = 'gates/G2.json'
        for r in primary:
            add(f"On {r['platform']}, {r['rejections']:,} of {r['tests']:,} primary tests rejected across {r['sections']} sections. The larger eligible rate was {rate(r)} for the {r['gene_class']} class."+
                (' This estimate was borderline under the prespecified rule.' if r['borderline'] else ''),src,r['platform']+' released',3)
        add(f"The prespecified cross-platform test of miscalibration was {v['H2'].replace('_',' ')}. These are rejection frequencies among gene–label pairs, which can reuse cells and genes. The number of independent tissue samples is much smaller.",src,'H2 and primary rows',3)
    elif len(valid):
        add('The primary cross-platform endpoint could not be estimated. Missing combinations cannot be interpreted as zero false discoveries.',oper,'H2')
    if len(tested):
        shown = tested[(tested.generator==gates[2]['generator'])&(tested['size']>=100)]
        fig(3,f"Null tests for {len(shown):,} primary mask placements on {shown.section_id.nunique()} sections, pooling sizes from the primary analysis. Heatmaps give per-test rejection. Discovery counts adjust across individual genes. Quantile curves average section and size summaries. The size panel includes all measured classes.",'E3/tables/masks.parquet|E3/tables/fpr.parquet','primary generator and size window')
    contrasts = inputs.get('mechanism',[])
    if contrasts:
        add('### What can be attributed to misassignment?')
        for c in contrasts:
            add(f"The contrast {c['contrast']} was {100*c['difference']:.2f} percentage points (95% interval {100*c['lo']:.2f} to {100*c['hi']:.2f}) across {c['n_sections']} sections."+
                (' Its interval crossed the directional decision boundary.' if c['borderline'] else ''),'gates/G2.json',c['contrast'],4)
        add('The mechanism hypothesis was '+v['H3'].replace('_',' ')+'. The foreign-gene contrast can also reflect baseline abundance and spatial structure.','gates/G2.json','H3',4)
        if figures[4]:
            z=table('E3/tables/Fig4.tsv')
            fig(4,f"Paired rates from {len(z)} sections. The visual comparison uses the upper spatial-autocorrelation stratum. The formal mechanism contrast pools intrinsic strata.",'E3/tables/Fig4.tsv','paired sections')
    if selection:
        add('### Calibration, applicability and detection')
        evidence = selection['rows']
        add(' '.join(f"{method} was classified as {quality.replace('_',' ')}." for method,quality in selection['quality'].items())+
            ' Incomplete coverage indicates that a candidate could not be assessed across all required settings. It does not show excess rejection in the settings without results.'+
            (' At least one interval included a calibration boundary.' if selection.get('borderline') else ''),'gates/G3.json','quality and coverage',5)
        for method in ['N0','N1','N2','N3','N4']:
            rates = [r for r in evidence if r['null']==method and r['scenario']=='base' and 'rate' in r]
            if rates:
                text = ', '.join(f"{r['platform']} {r['rate']:.1%} ({r['low']:.1%}–{r['high']:.1%})" for r in rates)
                power = selection['power20'].get(method)
                suffix = f" At the selection setting, detection reached {power:.1%}." if power is not None else ''
                add(f"Among evaluable placements, {method} had the following pooled rejection rates with intervals. {text}."+suffix,'E4/tables/selection.json',method+' base and power20',5)
        add(f"The formal remedy verdict was {v['H4'].replace('_',' ')}. The real positive controls did not meet eligibility criteria. Power estimates therefore refer to injected counts only.",'gates/G3.json|gates/G4.json','H4, retention',5)
        fig(5,f"Reference distributions evaluated against the available masks from {tested.section_id.nunique()} sections. Each curve or point conditions on successful placements. Coverage by scenario is recorded separately. Spikes are added to observed counts and the resampled statistics include overlap with the target.",'E3/tables/masks.parquet|E4/tables/selection.json','base and perturbation rows')
    fidelity = table('E5/tables/fidelity.tsv')
    if len(fidelity):
        add('### Published analyses' if v['H5']=='supported' else '### Supplementary re-analysis')
        calls = table('E5/tables/calls.parquet')
        if len(calls):
            analysis = calls[calls.primary & (calls.study=='D2')]
            original = analysis[analysis.original_call]
            first = fidelity.iloc[0]
            if len(analysis):
                add(f"PEtracer contributed {first.lineage_cells:,} lineage-labelled cells in {first.sections} sections from the expanded tumour. The local comparison formed {first.matched_pairs:,} disjoint pairs. Of {len(analysis)} genes, the unrestricted analysis called {len(original)}. Among those, {int(original.selected_call.sum())} retained support after local swaps. These counts describe the fitted comparison. They do not adjudicate experimental evidence.",'E5/tables/calls.parquet|E5/tables/fidelity.tsv','D2 primary tests',6)
                targets = analysis[analysis.gene.isin(['Cldn4','Fgf1','Fgfbp1'])]
                if len(targets):
                    add('Lineage and spatial Moran coefficients, respectively, were '+', '.join(
                        f"{r.reproduced_statistic:.3f} and {r.spatial_statistic:.3f} for {r.gene}" for r in targets.itertuples())+'.','E5/tables/calls.parquet','fidelity target genes',6)
                fig(6,f"Lineage autocorrelation in the expanded PEtracer tumour. Each row represents a gene passing the original permutation analysis ({len(original)} genes). Points compare adjusted p-values for the same statistic. The dashed line marks the decision level. The permutation analysis is distinct from the analytic approximation in the source code.",'E5/tables/calls.parquet','D2 primary original calls')
        add(' '.join(f"{r.study} reproduction status was {r.fidelity}." for r in fidelity.itertuples())+
            (' The matched analysis was exploratory because no candidate qualified.' if not selected else '')+
            f" The changed-call hypothesis was {v['H5'].replace('_',' ')}.",'E5/tables/fidelity.tsv|gates/G4.json','fidelity and H5',6)
        for c in changes:
            add(f"Of {c['calls']} reproduced calls in {c['study']}, {c['fraction']:.1%} were not supported by this analysis under a geometry-preserving null. Independent validation remains informative.",'gates/G4.json',c['study'],6)
    add('## Discussion')
    if v['H1']=='refuted':
        add('The compact patches used in the simulation poorly represented the typical observed clade. This limits the external validity of the largest simulated rejection rates. A low same-label fraction can coexist with clustering on a larger scale. A lineage spread across a tumour region can encounter a distinct microenvironment even when most immediate neighbours belong to other lineages.','gates/G1.json','observed compactness',2)
    if len(check):
        add('Discrete p-values limit the interpretation of a small number of adjusted discoveries. With the chosen Monte Carlo resolution, the two-sided mean test cannot attain a p-value below 0.01. The range test cannot cross its original strict Bonferroni threshold when more than 120 genes are tested. Marginal calibration and adjusted discovery counts answer different questions.','design.json|E3/tables/instrument_check.tsv','MC resolution and T3 shuffles')
    add('The scattered-label control asks whether randomly selected cells are unusual. A compact lineage samples a different distribution of neighbourhoods. When counts vary over space, a test based on arbitrary cells can have a narrower reference distribution than a test based on equally clustered cells. Summing markers can amplify this difference by reducing the contribution of independent counting noise.')
    add('The distinction matters for interpretation of SpaceBar and PEtracer. A scrambled-label score and a phylogenetic autocorrelation describe different statistics. A rejection frequency for a single synthetic group cannot be directly substituted for either published error rate. The local comparison in SpaceBar illustrates how to check for a shared neighbourhood. Mitchel et al. address contamination at the molecule level, whereas smiDE models expression dependence. Neither operation creates independent observations of the same lineage at different locations.',bib,'Kinsler, Koblan, Mitchel, Vasconcelos')
    add('The practical question is which counterfactual locations are credible. A relabelled patch may land in a biologically inaccessible compartment. A tightly matched comparison can instead discard nearly every cell in the patch interior. Both procedures change the population being compared. We recommend reporting match coverage, an empirical null and sensitivity to the size of the clone together.')
    add(limitations)

    add('## Methods')
    add(f"An autonomous AI agent planned implementation details and executed the study under the supplied SPACECLONES protocol, version {design['protocol']}. The protocol established the decision rules before real-data results. The master seed was {design['seed']}. Deterministic substreams use the section, experiment and condition identifiers. The simulation uses seed {design['toy_seed']}.", 'design.json','protocol, seed, toy_seed')
    add('### Lattice benchmark')
    add(f"We simulated {design['n']} tissues per architecture on a periodic {design['width']} × {design['width']} grid. Islands occupy the upper 30% of a Gaussian-smoothed noise field (scale 2.5 cells). For regional tissue, we smoothed at scale 8 cells, standardized the field, and set stromal probabilities to 0.20 plus 0.10 times the field, clipped to 0.02–0.38. Independent Poisson means were 20 counts per stromal gene and either 2 or zero per epithelial gene. Each molecule moved with the specified probability to a uniformly chosen cardinal neighbour. The growth graph used epithelial edges with independent unit exponential passage times. Each tissue shared one edge realization among all founders.",'design.json|E0/tables/reference_local.json','simulation design and labels',1)
    add(f"The first {', '.join(map(str,design['sizes']))} cells reached from each founder defined nested clones. We compared the clone mean to other epithelial cells using the supplied normal approximation to sampling without replacement. Independent random priorities gave the scattered controls. A second test ranked the first clone among all {design['m']} placements, doubling the smaller inclusive tail and capping at unity. Adding signal before transfer provided the toy power analysis. Tissue bootstrap intervals resample complete simulated tissues, retaining all overlapping placements and pairing the methods.",'design.json','sizes, m',1)
    if len(adm):
        add('### Data admission and measurement')
        add('We required open processed counts, spatial positions convertible to micrometres, section identifiers and at least 1,000 eligible cells in a section. We retained depositor annotations where possible, then used the most correlated log-normalized dissociated type centroid on shared genes with a minimum correlation of 0.2. The eligible population was malignant, epithelial or the most frequent type in that order. Untyped sections contributed only where cell-type information was unnecessary. We used raw counts, excluding individual genes detected in fewer than 20 eligible cells or with zero variance. Foreign scores sum the full reference-defined sets.','design.json|admission.tsv','admission and benchmark rules')
    if geometry or len(spill):
        add('We connected Delaunay neighbours after pruning edges longer than three times the median nearest-neighbour distance. The sensitivity graph symmetrized six-neighbour edges. For each label, we averaged the within-label fraction of neighbours over members with positive degree. We recorded heterotypic contact, connected components, radius of gyration relative to an equal-density disc and a standardized join count. For PEtracer we considered seeded tumours and tree cuts nearest the planned median sizes, removing duplicate memberships within a section from primary counts.','design.json','analysis and geometry')
        add('A gene was foreign if mean expression in the eligible type was below 1% of the maximum across other types and fewer than 2% of eligible reference cells expressed it. We varied the mean cutoff to 0.5% and 5%. When no suitable dissociated reference was available, the reference used cells surrounded by their own type out to two graph steps. We regressed each cell’s foreign count on summed adjacent foreign counts with an intercept. This slope has no direct interpretation as a molecular transfer probability.','design.json','analysis and e2')
    if len(check):
        scale = json.loads((base/'E3/tables/scale.json').read_text()) if (base/'E3/tables/scale.json').exists() else {}
        add('### Null labels and calibration')
        if scale:
            add(f"Timing the first usable section selected {scale['level']}. Dispersed null labels were sampled uniformly without replacement. We grew compact labels on connected components large enough to hold them, dispersing a fraction by local swaps where scheduled. For transplants we sampled a nearest available template at least as large as the target and randomly subsampled excess members. We rotated the centred coordinates, translated to a uniform eligible anchor and assigned the nearest unused eligible cell. We rejected placements with more than 10% of distances exceeding twice the median eligible nearest-neighbour distance. This conditioning favours regions in which a template fits.",'E3/tables/scale.json|design.json','scale and placement')
        add('We screened each method on 200 scattered labels of size 100 within a section, retaining rejection frequencies of 3–7% among individual genes at the 5% level. The screen assessed marginal p-values before multiple-testing adjustment. We used a tie-corrected rank sum (T1), a permutation of the difference in means (T2), the range of group means relative to its scrambled expectation (T3), a within-label Moran statistic (T4), a predictive t contrast against disjoint background pseudobulks (T5) and a quadratic coordinate regression with adjacent other-type expression (T6). The single-label T3 comparison used the complement as its second group with 12,000 scrambles. The original score required a ratio of at least 2 and a Bonferroni-adjusted tail below 0.01. T4 used a clique without loops. The background pools in T5 are synthetic and provide no independent biological replication.','design.json|E3/tables/instrument_check.tsv','instrument and test definitions')
        add('We stratified non-foreign genes by thirds of Moran’s I on the induced eligible graph. We applied Benjamini–Hochberg correction across individual genes per label. Scheduled interaction tests used the LIANA CellPhoneDB implementation on clone cells and immediate non-eligible neighbours, with separate human and mouse resources. The interaction endpoint did not enter the primary decision.','design.json','benchmark and eligibility')
        add(f"With {design['draws']} reference draws, two-sided mean tests double the smaller of the inclusive upper and lower tail proportions after including the observed statistic. We used the same reference bank for labels of a given size within a section. We sampled {design['boot']:,} bootstrap replicates, resampling sections when at least three contributed and label placements otherwise. Intervals are percentile intervals. They are conditional on the observed reference banks and the winning class. No multiplicity correction was applied to the descriptive intervals.",'design.json','draws, boot')
    if selection:
        add('We compared unrestricted randomization (N0), model-based regrowth (N1), rigid relocation (N2), translation with reflection at bounding-box edges (N3) and disjoint local pairs with random sign flips (N4). For N3 we shifted each available synthetic mask separately. Matching used standardized contact and neighbouring foreign expression. Sensitivity conditions included local dispersal, placement of real templates, boundary swaps and altered type eligibility where possible. Variogram matching (N5) was a stretch analysis and was not run. We added Poisson increments scaled to the mean of each cell and its graph neighbours for a seeded subset of intrinsic genes. A relocated mask retained any overlapping injected counts.','design.json|E4/tables/selection.json','nulls and power')
    if len(fidelity):
        first = fidelity.iloc[0]
        add(f"In the expanded PEtracer specimen we connected cells sharing an ancestor within ten days in the collapsed tree. Spatial edges joined malignant cells within 100 μm in a section. We omitted isolates and evaluated raw-count Moran statistics with {first.draws:,} permutations, controlling the false discovery rate across genes. The study-specific local analysis matched cells from different families within that radius on proximity, heterotypic contact and neighbouring foreign expression. Swaps were restricted to disjoint pairs. We repeated the lineage analysis at higher observed-site coverage.",'E5/tables/fidelity.tsv|design.json','D2 local permutations')
    add('### Decision rules')
    add('Compactness required a median within-clone fraction of at least 0.5 for labels with at least 25 members in two datasets. The primary error endpoint pooled sizes of 100 or more on released tissue, preferring T2 to T1. It used the larger rejection rate across foreign genes and scores, switching to the highest intrinsic third only when foreign references were unavailable throughout. Support required at least 15% rejection on two platforms. Refutation required at most 7.5% throughout at least two platforms. Mechanism required two predicted contrasts whose intervals excluded zero. Calibration required 3–7% across platforms and perturbations, with 2–10% classified as approximate. Power at size 100 and a 20% increment ranked qualifying methods. Re-analysis required successful fidelity and at least five reproduced calls. Loss of 25% in a qualifying study supported change. Missing endpoints were left unevaluated.','design.json','protocol thresholds')
    add('## Data and code availability')
    if len(adm):
        for r in adm.itertuples():
            add(f"**{r.dataset}** · {r.source} · {r.status.replace('_',' ')}"+(f" ({r.reason.replace('_',' ')})" if r.reason else '')+'.','admission.tsv',r.dataset)
    if len(valid) and 'S1' in set(valid.dataset):
        add('The lung reference from Dong et al. was obtained from CELLxGENE under CC BY 4.0. We grouped its annotations into broad cell types and transferred labels to the spatial sections.','admission.tsv','S1')
    if len(valid) and 'S3' in set(valid.dataset):
        add('The processed tissue arrays from Wang et al. were obtained from the Zenodo release listed above under CC BY 4.0. We converted available matrices to section-level objects.','admission.tsv','S3')
    add('The local package contains the controller, version pins, configurations, gate decisions, figure tables and claim ledger. Raw deposits are excluded. Public availability of a deposit does not establish permission to redistribute derivatives. No submission or public data deposit was made.')
    pins = dict(s.split('==',1) for s in (base/'versions.txt').read_text().splitlines() if '==' in s)
    add('Analysis packages included '+', '.join(k+' '+pins[k] for k in ['numpy','scipy','pandas','anndata','matplotlib'] if k in pins)+'. The full environment is recorded in requirements.txt.','versions.txt','named analysis packages')
    add('## References')
    for r in table(bib).itertuples():
        add(f"{r.author} ({r.year}). {r.title}. {r.venue}. [doi:{r.doi}](https://doi.org/{r.doi})",bib,r.key)
    (dest/'MANUSCRIPT.md').write_text('\n\n'.join(parts)+'\n',encoding='utf8')
    pd.DataFrame(ledger).to_csv(dest/'claims.tsv',sep='\t',index=False)
