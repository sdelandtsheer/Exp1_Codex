"""Source of the joint research article, supplementary results and numerical ledger."""
import json
import re
import sys
import hashlib
from pathlib import Path
import pandas as pd
import numpy as np
from tissue import I
R = I/'results'
P = I/'paper'
P.mkdir(exist_ok=True)
sys.path.insert(0,str(I.parent/'spaceclones/src/spaceclones'))
from journal_layout import Block,render_pdf,render_docx

tables={}
claims=[]
blocks=[]
citations=[]
bib=pd.read_csv(I/'literature/references.tsv',sep='\t',keep_default_na=False).set_index('id')
assert bib.index.is_unique


def data(name):
    if name not in tables:
        path=I/((name if '/' in name else 'results/'+name)+'.tsv')
        tables[name]=pd.read_csv(path,sep='\t')
    return tables[name]


def fmt(x,code):
    if code.startswith('p'):
        return f'{100*float(x):.{int(code[1:])}f}'
    if code=='n':
        assert float(x).is_integer()
        return str(int(x))
    return f'{float(x):.{int(code)}f}'


def get(file,col,code='p1',units=None,**where):
    unit=units
    t=data(file)
    for k,v in where.items():
        t=t[t[k]==v]
    if len(t)!=1:
        raise ValueError((file,col,where,len(t)))
    row=t.iloc[0]
    x=row[col]
    assert pd.notna(x)
    text=fmt(x,code)
    if not unit:
        unit='percent' if code.startswith('p') else 'count' if code=='n' else 'value'
    record=dict(source=(file if '/' in file else 'results/'+file)+'.tsv',
                selector=json.dumps(where,sort_keys=True),column=col,raw=float(x),format=code,
                printed=text,unit=unit,denominators=json.dumps({k:str(row[k]) for k in
                ['planned','generated','usable','tests','denominator','donors','tested','masks',
                 'sections','placed','assignments','n','genes','planned_donors','total','training'] if k in row and pd.notna(row[k])}))
    claims.append(record)
    return '{#'+str(len(claims))+'}'


def resolve(text):
    def insert(m):
        k=int(m.group(1))
        claims[k-1].update(block=len(blocks)+1,claim=k)
        return claims[k-1]['printed']
    def cite(m):
        keys=m.group(1).split(',')
        for k in keys:
            assert k in bib.index,k
            if k not in citations:
                citations.append(k)
        return '['+', '.join(str(citations.index(k)+1) for k in keys)+']'
    return re.sub(r'\[\[([a-zA-Z0-9,]+)\]\]',cite,re.sub(r'\{#(\d+)\}',insert,text))


def write(text,kind='body'):
    blocks.append(Block(kind,resolve(text)))


def h(text):
    write(text,'h2')


def sub(text):
    write(text,'h3')


def table(title,rows):
    blocks.append(Block('table',resolve(title),tuple(tuple(resolve(s) for s in r) for r in rows)))


def fig(n,title,caption):
    blocks.append(Block('figure',resolve(f'Figure {n}. {title}. {caption}'),image=I/f'figures/Fig{n}.png'))


def geo(gen='delta',f='panel',metric='rate',column='mean',code='p1',test='T2'):
    return get('geometry',column,code,'percentage points' if gen=='delta' and code.startswith('p') else None,
               split='test',feature=f,test=test,generator=gen,metric=metric)


def perf(m,e=0,metric='nominal',scope='available',col='mean',code='p1',feature='panel'):
    return get('performance',col,code,method=m,feature=feature,scope=scope,arm='method',effect=e,metric=metric)


def hist(k,col='estimate',code='p1'):
    return get('audit/reconciliation',col,code,headline_line=k)


def reg(method,col='rate',code='p1',layout='annotated',family='all',assignments='all'):
    return get('regions/tables/split_summary',col,code,layout=layout,family=family,
               assignments=assignments,method=method)


def count(subset,col):
    return get('inventory',col,'n',subset=subset)


def m1(s,feature='panel',rule='base',n=100,g='compact',col='rate',code='p1'):
    return get('m1',col,code,section='S2/GSM778015'+str(s),feature=feature,rule=rule,
               size=n,generator=g,test='T2')


def flow(col,method='Field'):
    return get('bands',col,'n',method=method)


def dh(method,col,code='p2'):
    return get('holm',col,code,method=method)


def probe(m,metric='rate'):
    return get('probe_summary','mean',method=m,metric=metric)


def stress(m,metric='edge_rate'):
    return get('stress_summary','mean',method=m,metric=metric)


def move_stat(m,col,code='n',scope='available'):
    return get('direction/m2',col,code,split='test',scope=scope,method=m,effect=20)


def S2comp(s,col):
    return get('eligibility/composition',col,section='S2/GSM778015'+str(s),
               level='membership',stratum='positive',label='outside_set')


def prepare():
    # Calculated quantities for the audit, with source columns retained.
    cross=data('audit/crosswalk')
    sect=data('audit/sections')
    a=sect[(sect.study=='Codex')&sect.codex_e3]
    b=sect[(sect.study=='Claude')&sect.claude_e3]
    eligible=cross[cross.codex_e3]
    summary=dict(first=len(a),second=len(b),shared=len(eligible),unique=len(a)+len(b)-len(eligible),
        same=int(eligible.eligibility.sum()),headlines=data('audit/reconciliation').headline_line.notna().sum(),
        replayed=len(data('regions/tables/replay')),registry=len(data('audit/claim_checks')))
    assert summary['first']==33 and summary['second']==15
    groups=data('regions/tables/sections')
    summary.update(mice=groups.mouse.nunique(),region_sections=len(groups),min_spots=groups.eligible.min(),
                   max_spots=groups.eligible.max(),retained=groups.retained.sum())
    inf=data('direction/injections').query("split=='test'")
    summary.update(zero_injection=inf.zero.sum(),realized=inf.actual_ratio.mean())
    cov=data('coverage').query("method=='Field' and rule=='base' and generator=='compact'")
    test=cov[cov.split=='test']
    train=cov[cov.split=='train']
    summary.update(test_planned=test.planned.sum(),test_usable=test.usable.sum(),
        train_usable=train.usable.sum(),train_positive=(train.usable>0).sum(),
        train_min=train.loc[train.usable>0,'usable'].min(),train_max=train.usable.max(),
        planned_coverage=test.usable.sum()/test.planned.sum(),zero_fields=(test.usable==0).sum(),
        application=(test.coverage>=.9).sum(),proposals=test.attempts.sum(),holes=test.hole.sum(),
        post_far=test.post_far.sum(),returned=test.returned.sum())
    summary.update(leave_lo=data('leaveout_geometry').delta.min(),leave_hi=data('leaveout_geometry').delta.max(),
        vector_checks=len(data('vectors').query("method=='Loose'")))
    tpl=data('audit/claude_templates').query("dataset=='D6' and size_class==100")
    summary.update(historical_pair=int(data('audit/reconciliation').query('headline_line==34').support.iloc[0].split()[0]),historical_common=int(data('audit/reconciliation').query('headline_line==38').support.iloc[0].split()[0]),tpl_min=tpl.points.min(),tpl_max=tpl.points.max(),tpl_count=len(tpl))
    old=json.loads((I.parent/'spaceclones/results/revision/control/summary.json').read_text())['primary']
    for k in ['patients','mean','two_sided_p']:
        summary['stroma_'+k]=old[k]
    pd.DataFrame([summary]).to_csv(R/'report.tsv',sep='\t',index=False,lineterminator='\n')


def stat(col,code='n'):
    return get('report',col,code)


def article():
    write('Benchmarking spatial randomization for apparent lineage effects in spatial transcriptomics','title')
    h('Abstract')
    sub('Background')
    write('Related cells often occupy the same tissue neighbourhood. A test that compares their expression with dispersed cells can therefore detect genuine regional differences even when ancestry has no effect. We asked which randomization schemes distinguish spatial sampling from an imposed clonal signal.')
    sub('Results')
    write(f'We placed synthetic groups on {count("all","sections")} sections across {count("all","platforms")} assay classes. The primary comparison used {count("train","donors")} training and {count("test","donors")} held-out patients with breast cancer. Among held-out cells with at least one assigned EPCAM or KRT8 transcript, unrestricted tests of an immune-marker sum rejected at a nominal 5% in {geo("compact")}% of compact and {geo("scatter")}% of scattered groups of 100 cells. The paired difference was {geo()} percentage points (95% patient bootstrap interval {geo(column="lo")} to {geo(column="hi")}). Within the first 200 of 1000 compact groups per patient, rigid and reflected shifts tested every target and rejected in {perf("Rigid")}% and {perf("Reflect")}%, respectively. Moving two groups together under a distance constraint yielded complete tests for {stat("planned_coverage","p1")}% of targets. On those with results, patient-specific rejection reached {perf("Field",col="worst_high")}%. With thresholds learned in training patients, a 20% simulated increase yielded {perf("Rigid",20,"transferred")}% detection at {perf("Rigid",0,"transferred")}% baseline rejection for rigid shifts. In mouse tissue, section-stratified spot tests rejected {reg("section_rank")}% of genes on average over {reg("section_rank","splits","n")} reallocations of the same 13 annotations.')
    sub('Conclusions')
    write('Single-group shifts reduced rejection under one synthetic growth law, with little sensitivity to modest increases. A field constraint changed which groups could be tested. Report unsuccessful placements, demonstrate error control on new donors and seek independent lineage replication before interpreting spatial enrichment as inheritance.')
    write('Keywords    Spatial transcriptomics, lineage tracing, randomization inference, spatial dependence, pseudoreplication, benchmark','note')
    h('Background')
    write('A clone expanding along a stromal boundary may share signals, immune neighbours and errors in transcript assignment. Even a perfectly measured lineage can then mark a region with unusual expression. Spatial barcoding and lineage recording make it possible to measure how transcriptional states vary within and between families [[Kinsler,Koblan,Jones,Gao]]. Interpreting a contrast as inherited requires an account of where the related cells could have occurred.')
    write('Cells from one individual share sources of variation, and treating them as independent can distort tests [[Zimmerman,Squair,Murphy]]. Within a section, spatial structure adds another level. Segmentation can assign molecules across cell boundaries [[Mitchel,Bilous]]. Legitimate cell states, cellular composition and sampling depth can also vary spatially. Correlation models and contamination-aware differential expression address parts of this problem [[Ospina,Vasconcelos]]. The SOUR preprint jointly models lineage and location [[Weine]]. Lyu and colleagues compared geometry-restricted controls for responses around perturbation sources [[Lyu]]. Their near–far contrasts concern surrounding cells. Here the response is measured inside the labelled group.')
    write('The unresolved question is operational. Given one observed group, does moving its shape around the tissue generate an appropriate comparison? Random shifts can change dependence at boundaries [[Lotwick,Mrkvicka]]. A method can appear well calibrated by testing only easily moved groups, and a sensitive test may simply start with a high rejection rate. We therefore held counts and target groups fixed, varied the reference law and measured feasibility, null rejection and detection separately. We then asked what changes when the experimental unit is an annotated region rather than a spot.')

    h('Methods')
    sub('Question and analysis sequence')
    write('For a fixed section, eligibility rule, group size, generator and reference scheme, we estimated the probability of rejection over synthetic assignments. A label was generated without changing any measured count. Baseline rejection is a false attribution only if read as evidence for a direct effect of that label. A difference in regional means can be real. We did not estimate a false discovery rate for naturally occurring lineages.')
    write('We first audited two implementations of the same SPACECLONES protocol, designated A (reflected single-group movement) and B (rigid single-group movement). Both historical outcomes were known. We compared accessions, directed the same eligibility rules at shared barcodes and checked count matrices, coordinates and available denominators. We retained each historical analysis under its own pooling and tail rules. Supplement S1 describes the crosswalk. The new comparison was specified internally before testing the additional specimens. It was not externally registered. Training and evaluation patients came from the same study.')
    sub('Samples and measured features')
    write('We used Xenium breast-panel runs GSM9509156–GSM9509172 from GSE311609, taking the first run per patient and excluding technical repeats of B1 [[Bilous,S1]]. The first four accessions trained thresholds. The remaining thirteen evaluated them. We matched matrix barcodes to centroids and retained a cell if EPCAM or KRT8 was detected. These epithelial-associated markers provide a reproducible expression gate [[Chen]]. A single transcript suffices, so mixed cells and assignment errors may enter. We required at least 1000 eligible observations, known coordinates, all panel genes and a nonconstant summed score.')
    write('The prespecified response was the sum of raw CD4, CD8A and MS4A1 molecules in the focal group. We selected these immune-associated genes by annotation and availability [[Tietscher]]. They need not be exclusive to immune cells. Single-gene tests retained zeros. Sensitivities used library size, an epithelial comparator, the sum of per-cell panel fractions of library size, and the sum of log1p-transformed markers scaled to median positive depth. The comparator was CLDN4 where available and otherwise EPCAM, which also enters the gate. We permuted cell scores once within section, recorded broad type and depth decile. The new breast specimens had no independent type stratum, so this shuffle conditions only on depth.')
    write('We included context sections from Janesick breast tissue [[Janesick,S2]], lung Xenium [[Bilous,S1]] with a dissociated annotation reference [[Dong]], PEtracer mouse tumours [[Koblan,D2]], bead arrays and Slide-tags [[Jones,D4]], CosMx [[Plummer,S4]] and spatial bins [[Gao,D7]]. Histories supplied their eligibility masks. Comparisons among technologies were descriptive. In the two Janesick sections we repeated the analysis on the supervised malignant set, proxy-positive cells and all cells. For the malignant set we used counts overlapping nuclei at quality score ≥20 as a sensitivity. The change in counting compartment can alter depth and gene composition.')
    sub('How synthetic groups were placed')
    write('Coordinates were scaled by the median distance to the nearest other eligible observation. From a uniformly sampled founder we followed directed links to the six nearest eligible neighbours within three such distances. Independent unit-rate exponential traversal times defined the order of first arrival. We retained the first 100 sites. Each field contained two disjoint groups grown sequentially, with at most 20 founder attempts per group. Short growth failed and the second group was redrawn if it overlapped the first. Scattered labels sampled 100 sites uniformly without replacement. The focal statistic used the first compact group or the scattered sample. The second group made it possible to measure distortion after joint movement (Fig. 1).')
    write('Each evaluation and training section had 1000 attempts per generator. For the primary geometry comparison, five independent banks of 999 uniform samples each served consecutive batches of 200 attempts. The paired correction experiment used the first 200 compact fields and 199 references per test. We reduced the latter budget after timing placement without evaluating expression. Context designs used 200 attempts and 199 references. Failed placements remained in the planned denominator and contributed no test. We hashed sorted memberships within each label before analysis.')
    sub('Reference distributions')
    write('All harmonized tests used the same target cells and scores. For observation S and B reference totals, let L and U count reference values ≤ S and ≥ S. We used min{1, 2[1 + min(L,U)]/(B + 1)} and rejected at P ≤ 0.05. This inclusive convention is conservative under ties when assignments are exchangeable [[Phipson,Hemerik]]. A randomized-rank check assigned the observation a uniform slot among tied totals. Separate checks used an absolute deviation from the eligible mean and a tie-corrected normal approximation to the Wilcoxon rank sum.')
    fig(1,'Four sampling patterns on the same breast section','A, uniformly scattered sites. B, two disjoint groups grown on the eligible graph. C, a rotated Perturb-map annotation transferred to the same tissue. D, an accepted joint relocation of B. Points show occupied 60 μm bins, with coloured area increasing with membership. The grey background shows assigned marker counts per eligible cell, saturated at one. Illustrations use the first successful examples on the first shared section. The 1 mm scale applies to each panel.')
    write('Uniform sampling (N0) ignores geometry. N0z uses a normal tail for the absolute difference from the eligible mean with the root mean square deviation among uniform draws as its scale. Regrow repeats focal growth. The oracle independently repeats the full two-group generator and retains complete fields, including its overlap and retry rules. This positive calibration control knows how the labels were created. Banks of these reference groups were shared within each scenario, separately from the target draws.')
    write('Rigid translates the focal centroid to a uniform eligible anchor. We discarded a proposal if more than 10% of targets lay beyond two distance units of any site, then allocated nearest unused sites in order of increasing initial residual. Reflect uses the same anchors but folds coordinates at the sides of the eligible bounding rectangle and assigns nearest unused sites in membership order. Reflection places points back inside a box, which may contain large gaps in actual tissue. Reflect has no distance cutoff.')
    write('Field applies the same reflected vector to both groups, assigning the focal group first and excluding previously used sites across the field. We rejected a proposal if any assignment exceeded six units or if more than 10% exceeded two units in either group. Equal distances were resolved by row index. Requiring all 199 references within 6000 proposals defines a complete test. We separately allowed the historical rigid minimum of 99 draws. We measured collisions, displacement, radius, between-group centroid distances, adjacency and overlap. Additional controls used rotation, paired local swaps and unfiltered field movement (Supplement S2).')
    sub('Added counts, matched error and transfer')
    write('To measure sensitivity we added independent Poisson counts to each panel gene in each focal cell. Its expected increment was 5%, 10%, 20% or 40% of the mean over that cell and its six nearest neighbours. The 20% condition was primary. We retained the original matching variables and library sizes. Every method saw identical increments. A reference containing focal cells received their increments too. For a sensitivity we froze all reference scores. Detection denotes rejection after injection, including retained baseline calls. We also counted newly positive and lost calls.')
    write('We report three operating points. Nominal testing used the fixed 0.05 cutoff. Error matching within an evaluation donor selected the first attainable P threshold at which the baseline rejection fraction reached 5%. If rejection just below the threshold was a and including the boundary gave b, each boundary observation received weight (0.05 − a)/(b − a). We applied this rule to injected observations. This descriptive comparison uses evaluation outcomes. For transfer, each training donor with usable tests contributed equal probability mass to the baseline distribution. The resulting cutoff and boundary weight were applied unchanged to each evaluation donor. Every power comparison is accompanied by its achieved baseline rejection.')
    sub('Statistical units and decision rules')
    write('We averaged within section, then within donor, with equal weights for donors. We used paired percentile intervals from 10000 resamples of donors, preserving all sections, methods and targets. We show individual estimates without donor intervals where fewer than three donors were available. Monte Carlo uncertainty in the primary mean difference uses the variance among five independent batches per patient. Genes, shifts and repeated assignments do not contribute additional donors.')
    write('The primary contrast was compact minus scattered rejection on the summed panel. We compared Rigid, Reflect and Field with N0 on identical feasible masks by two-sided exact sign tests of donor differences, discarding ties, with Holm correction [[Holm]]. We also report the intersection across methods. Simultaneous intervals for the three mean shifts use Bonferroni-adjusted bootstrap percentiles. A restricted calibration claim required at least 90% usable targets in each evaluation patient and a simultaneous 95% interval wholly inside 3–7% for the patient mean. The wider 2–10% band is descriptive. Universal support would require complete coverage over the full historical design. Secondary endpoints and post-review analyses are exploratory.')
    sub('Annotated regions and experimental replication')
    write('We reconstructed tumour annotations in four Perturb-map Visium sections [[Dhainaut,D6,D6Code]]. We considered every allocation of four generic KP annotations against nine others. For each allocation, we compared section-stratified spot ranks [[VanElteren,Liang]], Welch tests on region means and log-normalized region totals with section intercepts. We applied Benjamini–Hochberg correction across genes separately within each allocation at 5% [[Benjamini]]. The fractions rejected at nominal P < 0.05 and the counts passing multiplicity correction answer different questions. We repeated the tests with one selected annotation per section, within-section shuffles and spatial patches placed without expression. Supplement S4 gives normalization, feature exclusion and assignment details.')
    write('We compared a separate pathologist-defined immune infiltrate with invasive carcinoma using HER2ST annotations [[Andersson,HER2ST]]. We pooled marker counts per 10000 molecules within each compartment and used all sign flips of patient differences. We required both regions and the complete panel. The historical comparison of connective tissue and invasive cancer used different markers. These checks address regional biology only.')
    sub('Computational provenance and AI use')
    write('Separate random streams derive from master seed 20261218 and task identifiers by SHA-256. We retained the original studies and distinguished predeclared analyses from follow-up checks. AI systems designed and implemented the analyses, ran the computations, checked references, produced the figures and drafted and revised the text. The critical reviews were internal AI exercises. No independent human review or approval is represented.')

    h('Results')
    sub('How much material was independent?')
    write(f'The two historical analyses scheduled {stat("first")} and {stat("second")} sections. Of {stat("shared")} shared acquisitions, only {stat("same")} used identical eligible populations. The union contained {stat("unique")} acquisitions. Only two sections had matching eligibility and marker sums in both analyses. These were serial sections from the same Janesick biopsy. Their marker lists differed even there. Ordered barcodes, counts, coordinates and eligibility agreed on both. The historical percentages therefore describe overlapping experiments with different targets (Fig. 2).')
    write(f'The new benchmark included {count("all","eligible")} eligible observations on {count("all","sections")} sections (Table 1). We recorded {count("all","placed")} successful placements among {count("all","requests")} requests across the main and sensitivity designs, including repeated use of the same tissues. All primary breast assignments succeeded. Elsewhere, unavailable templates and poor spatial fits reduced the population that could be tested (Supplement S3).')
    rows=[['Analysis','Sections','Eligible','Sources','Role']]
    for key,label,role in [('train','Breast training','Thresholds'),('test','Breast evaluation','Primary'),
                           ('context','Reused tissues','Sensitivity'),('all','Total','Distinct sections')]:
        rows.append([label,count(key,'sections'),count(key,'eligible'),count(key,'donors'),role])
    table('Table 1. Sampling units in the new benchmark',rows)
    write(f'Sources count identifiable donor units. The {count("all","unresolved")} unresolved context sections contribute to descriptive comparisons only. The breast evaluation is entirely Xenium. Cells, nuclei, beads and bins remain distinct measurement units. The regional controls and shape donors are outside these totals.','note')
    sub('Local sampling produced mostly marker deficits')
    write(f'Among {get("direction/m1","tested","n",split="test",generator="compact")} held-out compact groups, {get("direction/m1","rejected","n",split="test",generator="compact")} rejected under uniform sampling, compared with {get("direction/m1","rejected","n",split="test",generator="scatter")} scattered groups. The difference of {geo()} percentage points was positive in all {get("precision","positive","n")} patients. Its Monte Carlo standard error was {get("precision","mc_se","p2")} points. Leaving one patient out gave estimates from {stat("leave_lo","p1")} to {stat("leave_hi","p1")} points.')
    write(f'Of the compact rejections, {get("direction/m1","lower","n",split="test",generator="compact")} ({get("direction/m1","lower_share",split="test",generator="compact")}%) were deficits. Randomizing tied ranks gave {geo("compact",metric="randomized")}% compact and {geo("scatter",metric="randomized")}% scattered rejection. Compact-group totals varied {geo("compact",metric="variance_ratio",code="2")} times as much as predicted by uniform sampling without replacement, against {geo("scatter",metric="variance_ratio",code="2")} for scattered labels. Within each compact group a mean {geo("compact",metric="same")}% of nearest-neighbour links stayed inside the group.')
    fig(2,'The compact–scattered difference varied across tissues','A, paired rejection fractions in each held-out patient, sorted by difference. B, reused or contextual sections, with one row per section. The first three rows in B are bead arrays. C, historical platform summaries under implementation A or B. These use different panels, templates and denominators. Lines mark 5%.')
    sub('Cell selection and expression scale changed the signal')
    write(f'The compact–scattered difference was {geo(f="CD4")} points for CD4, {geo(f="CD8A")} for CD8A and {geo(f="MS4A1")} for MS4A1. It reached {geo(f="depth")} points for total library size. Dividing the panel by library size left a {geo(f="normalized")}-point gap. Matching reference groups by depth decile and by which epithelial markers were detected gave {probe("DepthGate")}% rejection for compact groups. Shuffling panel scores within depth strata reduced the gap to {geo(f="shuffled")} points (Fig. 3). Local variation beyond our coarse depth adjustment contributed to the signal.')
    write(f'On the two sections of the shared biopsy, compact rejection was {m1(3)}% and {m1(4)}% among supervised malignant cells, {m1(3,rule="epithelial")}% and {m1(4,rule="epithelial")}% under the expression gate, and {m1(3,rule="expanded")}% and {m1(4,rule="expanded")}% using all cells. In a post hoc cross-tabulation, cells outside the supervised malignant set accounted for {S2comp(3,"fraction_of_gate_panel")}% and {S2comp(4,"fraction_of_gate_panel")}% of panel molecules in gate-positive cells. Immune-labelled cells alone contributed {get("eligibility/composition","fraction_of_gate_panel",section="S2/GSM7780153",level="broad",stratum="positive",label="immune")}% and {get("eligibility/composition","fraction_of_gate_panel",section="S2/GSM7780154",level="broad",stratum="positive",label="immune")}%. The gate therefore captures a mixture of populations in this biopsy. The proportions cannot be transferred to the evaluation series.')
    write(f'Restricting counts to nuclei in the supervised set yielded {m1(3,"nuclear")}% and {m1(4,"nuclear")}% rejection. The reduction could reflect altered molecular assignment, loss of cytoplasmic signal or reduced depth. This comparison does not separate those explanations.')
    fig(3,'Composition and measurement affect apparent group differences','A, equal-patient means and 95% patient bootstrap intervals. Fraction denotes panel counts divided by depth. Shuffled denotes permutation within depth deciles. B, supervised malignant cells, the EPCAM or KRT8 proxy and all cells on two serial sections. C, counts assigned to entire cells or restricted to nuclei for the malignant set. Bar colours identify the same sections in B and C.')
    sub('Which units can be relabelled?')
    write(f'Perturb-map contributed {stat("region_sections")} sections from {stat("mice")} mice. Only {stat("min_spots")}–{stat("max_spots")} tumour spots per section were eligible, below the original 1000-spot minimum. The phenotype labels followed expression clustering, and generic KP labels spanned disconnected components. Imaging of adjacent sections informed annotations but did not give an independent boundary and genotype for every group. We retained this example as a diagnostic of replication (Fig. 4).')
    write(f'Across {reg("section_rank","splits","n")} allocations of the same material, section-stratified ranks rejected {reg("section_rank",code="p2")}% of {reg("section_rank","genes","n")} genes on average. The median number passing multiplicity correction was {reg("section_rank","median","n")}. A Welch comparison of region means rejected {reg("region_welch",code="p2")}%, with median {reg("region_welch","median","n")} discoveries. Restricting to {reg("section_rank","splits","n",assignments="balanced")} section-balanced assignments raised region-mean rejection to {reg("region_welch",code="p2",assignments="balanced")}%. For the balanced allocations, region totals with section intercepts gave {reg("pseudobulk_blocked",code="p2",assignments="balanced")}%, compared with {reg("pseudobulk_blocked",code="p2")}% over all {reg("pseudobulk_blocked","estimable","n")} estimable splits.')
    write(f'After shuffling spot membership within sections, stratified rank rejection fell to {reg("section_rank",layout="shuffle")}%. Pooled ranks still rejected {reg("pooled_rank",layout="shuffle")}%, despite section centring. Omitting an approximate set of grouping genes left {reg("section_rank","genes","n",family="without_proxy")} genes and {reg("section_rank",family="without_proxy")}% rejection. Matched-size patches placed without consulting expression yielded {reg("section_rank",layout="kp_support")}% on the expression-selected KP support and {reg("section_rank",layout="tissue")}% across annotated tissue. Local sampling can capture regional differences under either rule. Cell composition varies across tissue.')
    def budget(col,e,code="p1"):
        return get('regions/tables/r3_budget',col,code,budget=2000,platform='Xenium',unit='clone',effect=e)
    write(f'In a fixed-budget simulation from B across {budget("paired_sections",.2,"n")} paired Xenium sections, a group-level Welch test with 20 groups of 100 cells per arm gave {budget("many_rate",.2)}% detection after a 20% increase, versus {budget("few_rate",.2)}% with five groups of 400. Baseline rejection was {budget("many_rate",0)}% and {budget("few_rate",0)}%, respectively. Groups were disjoint within each draw. The comparison does not quantify the benefit of adding animals.')
    fig(4,'The unit of replication changes inference','A and B, cumulative fractions of arbitrary KP assignments below each rejection fraction or discovery count. B is linear through one and logarithmic above it. Blocked totals exclude an unestimable split. C, nominal rejection by stratified ranks and region means on annotated groups, within-section shuffles, patches on the KP support (1) and patches on the tissue (2). D, group-level tests with 2000 cells per arm on paired Xenium sections. Dotted lines indicate 5%.')
    sub('Relocation reduced average rejection but altered coverage')
    write(f'On the smaller paired design, N0 rejected {perf("N0")}% of compact groups. Rigid gave {dh("Rigid","baseline")}% (simultaneous 95% interval {dh("Rigid","low")}–{dh("Rigid","high")}%) and Reflect {dh("Reflect","baseline")}% ({dh("Reflect","low")}–{dh("Reflect","high")}%). Each tested every target and met the donor-mean criterion after simultaneous adjustment. Rigid fell inside 3–7% in {flow("within_3_7","Rigid")} patients and Reflect in {flow("within_3_7","Reflect")} (Fig. 5). Neither range guarantees calibration for a new patient.')
    write(f'Field completed {stat("test_usable")} of {stat("test_planned")} tests. Only {stat("application")} patients reached 90% coverage and {stat("zero_fields")} had no tests. Across {dh("Field","donors","n")} evaluable patients Field rejected {perf("Field")}% (simultaneous 95% interval {dh("Field","low")}–{dh("Field","high")}%), against {perf("N0",scope="common")}% for N0 on the same masks. The upper limit exceeded 7%. Field failed both criteria, so the three methods did not jointly qualify. Sign tests favoured lower rejection for each shift (largest Holm-adjusted P = {dh("Field","holm","4")}). These tests measure direction. They cannot establish equivalence to 5%.')
    def sel(status):
        return get('selection_total','rate',method='N0',status=status)
    write(f'Weighting masks equally instead of patients, N0 rejected {sel(True)}% of complete Field targets and {sel(False)}% of the remainder. The coverage loss changes the sample being compared. Field and Reflect disagreed on {get("selection_total","changes","n",method="Field",status=True)} shared calls. In {stat("vector_checks")} follow-up fields, moving both groups together without the fit filter reproduced every focal Reflect result. The first group was allocated before the second. Requiring fit for both groups changed which translations entered the focal reference. Of {stat("vector_checks")} follow-up fields, {get("fit_summary","tested","n",support="available",method="focal")} supported a distance filter on the first group alone and {get("fit_summary","tested","n",support="available",method="field")} supported it on both. On the shared subset the corresponding rejection rates were {get("fit_summary","mean",support="common",method="focal")}% and {get("fit_summary","mean",support="common",method="field")}%.')
    write(f'Joint reflection did preserve more of the relative geometry. Mean absolute fractional change in centroid distance was {stress("Loose","spacing_change")}% for an unfiltered shared vector and {stress("Independent","spacing_change")}% for independent vectors. Cross-group contacts were scarce at baseline. Independent movement produced overlap in {stress("Independent","overlap")}% of proposed fields. Neither transformation guaranteed preservation of intergroup distances.')
    fig(5,'Calibration and the cost of requiring a complete field','A, rejection percentages for each patient among complete tests. Asterisks flag less than 90% coverage. Dashes indicate no evaluable masks. B, the percentage of 200 fields meeting the reference requirement. The vertical line marks the coverage threshold. All other displayed methods returned complete tests for these cases.')

    sub('Detection depended on how error was matched')
    write(f'At a nominal 5% threshold, adding counts decreased N0 rejection from {perf("N0")}% to {perf("N0",20)}% (Table 2). It erased {move_stat("N0","losses")} lower-tail calls and generated {move_stat("N0","gains")} upper-tail calls. Rigid gained {move_stat("Rigid","gains")} calls and lost {move_stat("Rigid","losses")}. The mean realized increase was {stat("realized","p1")}% across patients. The local Poisson model added no molecules to {stat("zero_injection")} focal groups. A positive expected increment need not increase two-sided significance.')
    rows=[['Reference','Usable','Base','Added','Matched','Test base','Test added']]
    for name in ['N0','N0z','Regrow','Oracle','Rigid','Reflect','Field']:
        rows.append([name,flow('usable',name),perf(name),perf(name,20),perf(name,20,'matched'),
                     perf(name,0,'transferred'),perf(name,20,'transferred')])
    table('Table 2. Detection at three operating points',rows)
    write('Values after usable counts are percentages. Base and Added use nominal testing without and with the 20% injection. Matched fixes baseline rejection to 5% within each evaluation patient by fractional boundary decisions. The last two columns transfer thresholds from training patients. Each row averages patients with usable tests for that method. Supplement S5 reports the common intersection.','note')
    write(f'With 199 draws, N0 assigned its minimum P value to an average {get("direction/resolution","through",split="test",scope="available",method="N0")}% of baseline targets. Reaching 5% therefore required fractional rejection at that minimum. With a fresh uniform bank of 9999 draws, matched detection shifted from {perf("N0",20,"matched")}% to {probe("N0_high","matched")}%. Even at that resolution {probe("N0_high","min_mass")}% of baseline groups reached the floor. The continuous approximation N0z yielded {perf("N0z",20,"matched")}% matched detection. That approximation also changes the model for the tail. These are sensitivities, not a basis for ranking methods.')
    write(f'With the training patients fixed, Rigid achieved {perf("Rigid",0,"transferred")}% baseline rejection (95% interval {perf("Rigid",0,"transferred",col="lo")}–{perf("Rigid",0,"transferred",col="hi")}%) and {perf("Rigid",20,"transferred")}% detection ({perf("Rigid",20,"transferred",col="lo")}–{perf("Rigid",20,"transferred",col="hi")}%). Reflect achieved {perf("Reflect",0,"transferred")}% ({perf("Reflect",0,"transferred",col="lo")}–{perf("Reflect",0,"transferred",col="hi")}%) and {perf("Reflect",20,"transferred")}% ({perf("Reflect",20,"transferred",col="lo")}–{perf("Reflect",20,"transferred",col="hi")}%). These pointwise intervals exclude training uncertainty. Field trained on only {stat("train_positive")} patients with {stat("train_min")} and {stat("train_max")} complete masks. A single mask therefore carried half the training weight. The resulting {perf("Field",0,"transferred")}% baseline rejection makes its apparently higher detection difficult to interpret. The same instability affects thresholds learned on the intersection (Fig. 6).')
    fig(6,'Detection at nominal, transferred and matched error','A, nominal rejection without and with added counts. B, thresholds transferred from the training set. A and B use available masks for each method. C, mean detection at matched error on common masks, using fractional rejection at each observed boundary. The diagonal marks equal baseline and post-injection rates. Thresholds for C were estimated on evaluation data.')
    sub('Limits of biological validation')
    write(f'The Tgfbr2-minus-KP comparison in Perturb-map involved only {get("regions/tables/annotation_panel","contributing_mice","n",observed=True)} informative mice. The mean mouse-level stromal contrast was {get("regions/tables/annotation_panel","panel_difference","2",observed=True)} log-scale units (two-sided sign-flip P = {get("regions/tables/annotation_panel","panel_sign_p","2",observed=True)}). Restricting permutations to preserve the number of labelled groups within each section changed the number of gene-wise stratified rank discoveries from {get("regions/tables/annotation","discoveries","n",family="all",method="unrestricted_exact")} to {get("regions/tables/annotation","discoveries","n",family="all",method="section_rank_exact")}. This changes the reference population and the attainable P values.')
    write(f'In HER2ST, {get("pathology_summary","higher","n",minimum=1)} of {get("pathology_summary","donors","n",minimum=1)} eligible patients showed higher marker concentration in immune infiltrates. The mean difference was {get("pathology_summary","mean","2",minimum=1)} per 10000 molecules (exact P = {get("pathology_summary","p","3",minimum=1)}). The association was inconclusive. An audit of PEtracer reproduced published coefficients after matching the source population, but the specified spatial ranking failed (Supplement S6). We could not estimate the fraction of published discoveries that a validated correction would change.')
    h('Discussion')
    write('When labels carry location but no imposed effect, ordinary cell permutation can give persuasive evidence for differences between groups. The strongest evidence here is the paired contrast across previously unused breast specimens. Most calls were deficits. Small contiguous groups can miss immune-rich boundaries that contribute many counts to a section-wide reference, just as a group lying along such a boundary can have an excess. The direction matters when comparing power after adding counts.')
    write('The two earlier assessments of relocation asked different questions. One required a complete grid across several challenges. The other accepted fewer references for difficult shapes and compared detection at equal empirical error. In our common experiment the two single-group procedures had quite similar average rejection. Their errors varied among patients and their ability to detect a modest increase was limited. An unfiltered shared vector with unique assignments across both groups reduced centroid-spacing distortion relative to independent shifts that permitted overlap. This comparison changes both constraints. Adding the distance constraint made about half the fields untestable. Removing failures before constructing a comparison changes the scientific target.')
    write('These observations complement spatial mixed models, expression-surrogate procedures and methods for joint estimation of lineage and spatial effects [[Ospina,Vasconcelos,Khatri,Weine]]. A generative model may ask about variance explained by ancestry across many relatives. A randomization test instead asks whether a particular group differs from a specified distribution of possible groups. Neither question identifies the causal effect of a clone confined to one niche without additional assumptions or replication. The geometry diagnostics extend the concerns raised for perturbation-centred receiver analyses [[Lyu]] to within-group expression tests.')
    sub('Practical recommendations')
    write('State what could plausibly have been assigned elsewhere. If the scientific question concerns abundance in a particular region, report that association directly. For lineage attribution, show the occupied area, the distribution of feasible alternative locations and the number of failed proposals. Contrast compact and scattered synthetic labels on the same measurement and population. Use independent donors to evaluate the achieved error of any threshold and report the full distribution of patient estimates. When comparing perturbations, preserve the unit at which the perturbation was assigned and block by donor. For assigned perturbations, prioritize independent animals and matched controls. For natural lineages, sample several independently barcoded families per compartment, seek lineages represented across compartments and identify contrasts without spatial overlap.')
    sub('Limitations')
    write('The evaluation used one breast panel and one marker gate, and the number of independent patients limits precision in the tails. A better experiment would cross externally imaged compartments and independently read lineage barcodes across donors. The gate can admit immune cells and mixtures. Molecule assignment, genuine signalling, depth and composition remain entangled. Regions constructed from RNA can carry the features later tested. Removing approximate grouping genes changes the population of genes and cannot undo the original selection.')
    write('The growth graph and boundary rule are choices. Even the oracle reproduces only our assumed generator. A field with two groups is a minimal joint design, and the rectangular boundary approximates a tissue that can contain disconnected islands. The injected signal uses measured local means and bypasses segmentation. Only training data from the same source study set the transferred cutoffs. The bootstrap represents variation among available patients under this design. It does not account for all prior analytical choices or establish portability to another laboratory.')
    h('Conclusions')
    write('Spatially restricted labels frequently identified expression differences without a lineage effect. Average rejection under single-group relocation fell within the prespecified band in a defined synthetic setting. Sensitivity remained modest and whole-field feasibility varied sharply. Evidence for inherited expression still requires biological replication that separates ancestry from place.')
    h('Declarations')
    sub('Ethics approval and consent to participate')
    write('This secondary computational study used public processed data. No participants were recruited, animals handled or personally identifying information collected for this analysis. Ethical oversight for the original collections is described by their source studies. No new institutional determination is asserted.')
    sub('Consent for publication')
    write('No identifying patient information or individual clinical images are presented.')
    sub('Availability of data and materials')
    write('Public accession numbers, source links, checksums and instructions for rebuilding the benchmark are provided in Additional file 1. The accompanying repository contains the analysis code, results, figures and numerical claim ledger. Raw expression matrices remain with the original providers. The software and dataset reuse terms require verification before redistribution beyond the repository.')
    sub('Competing interests, funding and contributions')
    write('This anonymous version contains no attributed funding, competing-interest or contributor statements. These declarations require confirmation by accountable investigators before submission.')
    sub('Acknowledgements and AI disclosure')
    write('We acknowledge the investigators who made the original datasets and analysis resources available. AI assistance extended to study design, code, statistical analysis, figure production, writing and internal review. The analysis and interpretation await independent scientific review.')
    h('Abbreviations')
    write('BH, Benjamini–Hochberg. KP, Kras and Trp53 mouse lung tumour model. ROC, receiver operating characteristic. N0, unrestricted sampling. N0z, its normal approximation. S2, the shared breast biopsy series. D6, Perturb-map.')

    h('Additional material')
    write('Additional file 1 (ZIP). Source tables in CSV format, the numeric evidence ledger and reproducibility instructions. The following supplement is included in this document. The original source reports and full machine-readable diagnostics are retained in the companion repository.')
    h('Supplementary methods and results')
    sub('S1. Why the historical estimates differ')
    write(f'We checked {stat("registry")} historical ledger entries for available source links or agreement with text and reconstructed {stat("headlines")} headline rows. The archived reflected implementation A used exactly sized groups transferred in physical coordinates. The rigid implementation B transferred all points of a shape in scaled units. Its larger size class contained {stat("tpl_count")} annotated templates spanning {stat("tpl_min")}–{stat("tpl_max")} spots. Treating its label of 100 as an exact count would conflate size and shape. A used marker sums on released counts, with section-specific test choice. B tested absolute deviations of transformed scores. The foreground and neighbouring-type definitions also differed.')
    rows=[['History','Assay','Sum rejected','Sum tested','Sum (%)','Gene (%)']]
    for history,lab,k,j in [('A','MERFISH',6,5),('A','Slide-tags',8,7),('A','Xenium',10,9),
        ('B','Visium',2,None),('B','Xenium',3,None),('B','bead array',4,None)]:
        gene=hist(j) if j else get('audit/reconciliation','estimate',study='Claude',metric='foreign_rejection',stratum=lab)
        rows.append([history,lab,hist(k,'numerator','n'),hist(k,'denominator','n'),hist(k),gene])
    table('Table S1. Historical rejection by assay and endpoint',rows)
    write('Counts refer to mask-by-marker-sum tests. The last column uses separate single-gene denominators. In A the MERFISH sections shared one mouse and the Slide-tags sections another. The Xenium summary in A includes lung tissue, whereas B used two breast sections. The historical bead-array inputs include SUMMIT [[Bracht,D5]]. These are native summaries without patient reweighting.','note')
    write(f'A completed {hist(14,code="n")} of {hist(13,code="n")} correction settings. Of these, {hist(15,code="n")} met 3–7% and {hist(16,code="n")} fell below 2%. On {stat("historical_pair")} paired masks, reflected versus uniform rejection was {hist(34)}% versus {hist(35)}% before injection and {hist(36)}% versus {hist(37)}% afterwards. The baseline used {hist(34,"denominator","n")} filtered-gene tests. The injected comparison used {hist(36,"denominator","n")} tests on 50 sampled intrinsic genes. These rates cannot be subtracted to estimate changes in calls. Restricting to {stat("historical_common")} masks shared by every method changed uniform baseline rejection to {hist(39)}%. In B the pooled rigid range was {hist(11,code="p2")}–{hist(12,code="p2")}%, described historically as approximate. Its pooled strata and tolerance for incomplete reference banks differed from A.')
    write(f'In B’s growth simulation at a 20% increase, nominal detection was {hist(26)}% for rigid relocation and {hist(23)}% for N0z. At matched error, the ordering reversed ({hist(27)}% versus {hist(24)}%). In its transferred size class, the nominal denominator included unavailable rigid tests as negative results, whereas its empirical curve dropped missing probabilities. B retains a coarse curve but lacks mask memberships and the individual probabilities needed to reconstruct the full empirical curve. We could verify the summary arithmetic, but could not pair those masks with A. We independently compared the algorithms on newly generated masks. Neither historical implementation applied the original whole-field rule.')
    sub('S2. Geometric and statistical implementation')
    write('The generator graph used directed nearest neighbours to make the growth law explicit and reproducible across platforms. The reference law is conditional on the eligible coordinates, graph, generator, retry limits and successful placement. For each proposal, the reflection map in a dimension of extent w was w − |(x mod 2w) − w| after shifting the lower bound to zero. A spatial grid searched outward to the lower bound on unseen distances. For the rigid pre-fit check, assignment proceeded in order of increasing initial nearest-site distance. The candidate search was exhaustive for 100 sites. These conventions harmonize the historical algorithms while retaining their different fit criteria.')
    write('Rotation applied a uniform angle to the focal shape and used the post-assignment distance check. Local pairing selected unused controls by depth decile and distance, searching up to 300 neighbours within 20 pitch units for a group of 100. We independently swapped each pair by a fair coin. The local comparison conditions on a different neighbourhood and requires an additional symmetry assumption. Alternative operations used the first 60 targets in the first two shared sections and in training B17 and evaluation B2. They were diagnostic only.')
    write(f'On the shared biopsy, for the same compact groups with 999 draws, absolute deviation on raw counts rejected in {get("preprocess","rate",section="S2/GSM7780153",method="absolute",transform="raw",generator="compact",B=999)}% and {get("preprocess","rate",section="S2/GSM7780154",method="absolute",transform="raw",generator="compact",B=999)}% of cases. Applying log1p after depth scaling the sum gave {get("preprocess","rate",section="S2/GSM7780153",method="absolute",transform="log_after_sum",generator="compact",B=999)}% and {get("preprocess","rate",section="S2/GSM7780154",method="absolute",transform="log_after_sum",generator="compact",B=999)}%. Additional file 1 crosses the transforms with both tail rules and draw counts. These single-biopsy sensitivities cannot quantify effects of the different historical marker definitions.')
    sub('S3. Failures and changes of placement law')
    write('We chose the smallest clade meeting the requested size in each of two PEtracer source mice. For D6 we used the two smallest suitable annotated groups. Subsampling excess members, we centred each shape in units of its source pitch, rotated it and allowed up to 200 anchors. A placement failed if more than 10% of assignments exceeded two recipient pitch units. Probes dispersed a quarter of members to unused sites within ten units or replaced 10% with unused graph neighbours at the boundary. All failed requests, including unavailable sizes, remain in the failure inventory.')
    rows=[['Generator','Size','Failure','Attempts lost']]
    for r in data('failures').query("status!='ok'").itertuples():
        rows.append([r.generator,str(r.size),r.status.replace('_',' '),
            get('failures','attempts','n',generator=r.generator,size=r.size,status=r.status)])
    table('Table S2. All unsuccessful target requests',rows)
    write('M2 and M3 denote source mice here. KP0 and KP1 denote annotated outlines. Component denotes short growth. Joint fit denotes failure of the second group. No neighbours denotes incomplete dispersal or swapping. Reference failures are recorded separately.','note')
    write(f'On held-out breast sections, Field attempted {stat("proposals")} vectors. The first failing criterion recorded {stat("holes")} excessive single distances and {stat("post_far")} cumulative distance violations. Only {stat("returned")} proposals were retained, including draws in incomplete banks. In the post-review challenge, we limited both founders to the half of sites closest to a rectangular edge. Rejection was {stress("N0")}% under unrestricted sampling, {stress("Rigid")}% for Rigid, {stress("Reflect")}% for Reflect and {stress("EdgeOracle")}% with the altered generator replayed. This positional restriction is a sensitivity test without a claim about growth at biological margins.')
    sub('S4. Stratification, label reuse and circularity')
    write('The four GSE193460 sections represented mouse 4 twice and mice 5 and 7 once. We retained whole nonperipheral tumour annotations spanning at least ten spots. The original pipeline used k-means grouping, WPRE detection and Leiden clustering before phenotypes were assigned. We kept genes detected in at least 10% of generic KP spots in every section. For the rank and region-mean tests we rescaled counts to the positive median library of selected KP and Tgfbr2 spots within section, applied log1p and centred within the relevant comparison. Van Elteren ranks weighted each section by the reciprocal of one plus its spot count. Pseudobulk tests summed raw counts by region and used log1p after scaling to 10000 molecules.')
    write('For the focused annotation contrast we compared four Tgfbr2 groups with all thirteen generic KP groups. We summed Col1a1, Col1a2, Col3a1, Dcn and Lum counts before region normalization to 10000 and log1p. We averaged within-section differences of group means first within each informative mouse and then across mice. Positive values indicate a higher Tgfbr2 score. The original grouping feature vectors were unavailable. For a sensitivity we excluded WPRE and the union of approximate variable-gene lists from both clustering stages. We also used five shuffled layouts and five sets of matched-size spatial groups per support. One assignment separated arms fully by section. The historical zero-variance rank rule returned no discoveries, whereas a blocked linear model could not estimate the group coefficient. These assignments repeatedly use the same material.')
    def res(label,col):
        return get('regions/tables/resolution',col,'n',design=label,family='all')
    write(f'For Tgfbr2, both exact gene-wise comparisons used the same absolute stratified rank statistic. Sign flips of the separate panel contrasts assumed symmetric independent paired differences. The Tgfbr2 comparison allowed {res("annotation_all","assignments")} assignments without blocking and {res("annotation_conditioned","assignments")} within section. Exact tests counted absolute statistics at least as large as observed, including the observed assignment. The earliest possible BH crossing rank was {res("annotation_all","first_bh_rank")} without blocking and {res("annotation_conditioned","first_bh_rank")} after blocking. For the balanced KP exercise it was {res("kp_balanced","first_bh_rank")}. Absence of BH calls with so few assignments is weak evidence for absence of an effect. Exchangeability of these expression-defined groups remains an assumption.')
    sub('S5. Operating points, transfer and uncertainty')
    rows=[['Reference','Base','Added','Matched','Test base','Test added']]
    for m in ['N0','N0z','Regrow','Oracle','Rigid','Reflect','Field']:
        rows.append([m]+[perf(m,e,metric,'common') for e,metric in [(0,'nominal'),(20,'nominal'),(20,'matched'),(0,'transferred'),(20,'transferred')]])
    table('Table S3. Common-mask performance at a 20% injection',rows)
    write(f'Percentages condition on the {stat("test_usable")} masks in {flow("total")} patients that yielded complete results for all arms. The last two columns transfer thresholds from the common training set, which is dominated by a single mask from one training patient. These numbers illustrate selection and instability. The oracle reproduces the generator on its own support. Conditioning observed masks on another method’s success can also invalidate that comparison.','note')
    rows=[['Method','Mean Δ','Low','High','Donors','Holm P']]
    for m in ['Rigid','Reflect','Field']:
        rows.append([m,dh(m,'mean'),dh(m,'lower'),dh(m,'upper'),dh(m,'donors','n'),dh(m,'holm','5')])
    table('Table S4. Paired changes in baseline rejection',rows)
    write('Mean differences and simultaneous 95% limits are percentage points relative to N0 on each method’s own support. The sign tests concern paired direction. The intervals estimate means. Each evaluation patient is weighted equally. No correction for multiplicity was applied to transfer analyses.','note')
    write(f'At the trained P cutoff of {get("curves","train_cut","2",donor="B1",method="Rigid",arm="method",feature="panel",scope="available",effect=0)}, Rigid and Reflect assigned boundary weights of {get("curves","train_weight","3",donor="B1",method="Rigid",arm="method",feature="panel",scope="available",effect=0)} and {get("curves","train_weight","3",donor="B1",method="Reflect",arm="method",feature="panel",scope="available",effect=0)}. Leaving out one training patient at a time gave achieved baseline ranges of {get("training_range","low",method="Rigid")}–{get("training_range","high",method="Rigid")}% for Rigid and {get("training_range","low",method="Reflect")}–{get("training_range","high",method="Reflect")}% for Reflect. Field spanned {get("training_range","low",method="Field")}–{get("training_range","high",method="Field")}%. With 999 independent growth draws for each of five batches, the generator control rejected {probe("Oracle")}% and unpaired regrowth {probe("Regrow")}%. We additionally recorded every method’s single-gene responses, threshold discontinuities, tie frequency, frozen-reference sensitivity and power curves. These alternatives were never used to choose the primary panel. The empirical ROC curves are descriptive because the same evaluation masks define the matching target and the injected outcomes.')
    sub('S6. Published statistics and controls')
    def agreement(k,col):
        return get('audit/reconciliation',col,'n',metric='coefficient_agreement',stratum=k)
    write(f'In PEtracer, the reconstruction using the source cell population matched the published spatial coefficient to two decimals for {agreement("source_spatial_i","numerator")} of {agreement("source_spatial_i","denominator")} genes [[D2S26,D2Code]]. Using the historical restricted population matched {agreement("e5_spatial","numerator")}. The original ranking requirement also failed on the published coefficients themselves. Recovering a number and satisfying that criterion are different outcomes. Without the prespecified fidelity and remedy gates there is no estimate of overturned discoveries.')
    write(f'The separate historical pathology analysis across {stat("stroma_patients")} patients estimated a mean connective-tissue excess of {stat("stroma_mean","2")} stromal counts per 10000 molecules (P = {stat("stroma_two_sided_p","3")}). In our new immune-panel analysis one section lacked MS4A1 and two lacked an immune compartment. Requiring at least ten spots per compartment retained {get("pathology_summary","donors","n",minimum=10)} patients, with a mean difference of {get("pathology_summary","mean","2",minimum=10)} per 10000 molecules (P = {get("pathology_summary","p","2",minimum=10)}). No public input supplied both independent replicate labels and an independently defined lineage response for the planned positive control.')
    sub('S7. Reproducibility and design changes')
    write('The analysis lock is commit 443a5bd in the companion repository. The fixed inputs, scoring decisions and seed fields are specified in the integration directory. Two implementation errors were corrected. A preliminary batched rank used exclusive tails. We replaced it with inclusive counts and regenerated the results on the same masks. An early coverage summary excluded patients without complete tests. Coverage now includes every planned patient. An extreme normal approximation underflow was flagged and floored at the smallest positive floating-point value in the export. Monte Carlo ranks remained strictly positive.')
    write('We independently checked the direction of rejected tests and the expression gate after inspecting results. Error matching, simulated transfer and biological replication are distinct targets [[Weber,Morris]]. The historical studies retain their original decisions. Single-group calibration in the specified evaluation domain does not meet the full protocol remedy criterion. The absence of independently established lineage responses and the historical fidelity failure remain unresolved.')

def build(render=True):
    import zipfile
    prepare()
    article()
    h('References')
    used=[]
    for j,key in enumerate(citations,1):
        a=bib.loc[key]
        link=('https://doi.org/'+a.doi) if a.doi else a.url
        write(f'{j}. {a.authors}. {a.title.rstrip(".")}. {a.journal}. {a.year}. {link}'+(' (accessed 18 December 2026).' if not a.doi else ''),'ref')
        used.append(dict(number=j,id=key,**a.to_dict()))
    assert all(r.get('block') for r in claims)
    for r in claims:
        b=blocks[r['block']-1]
        r['context']=b.text[:135]
        assert r['printed'] in str((b.text,b.rows))
    pd.DataFrame(claims).to_csv(P/'claims.tsv',sep='\t',index=False,lineterminator='\n')
    pd.DataFrame(used).to_csv(P/'bibliography.tsv',sep='\t',index=False,lineterminator='\n')
    md='\n\n'.join(b.markdown(P) for b in blocks)+'\n'
    assert not re.search(r'\{#|\[\[|codex|chatgpt|openai',md,re.I)
    (P/'SPACECLONES.md').write_text(md,encoding='utf-8')
    print(len(blocks),'blocks',len(claims),'claims',len(citations),'references',flush=True)
    if not render:
        return
    docx=P/'SPACECLONES.docx'
    render_docx(blocks,docx)
    # Normalize zip timestamps and remove shading from editable tables.
    with zipfile.ZipFile(docx) as z:
        parts={f:z.read(f) for f in z.namelist()}
    with zipfile.ZipFile(docx,'w') as z:
        for name,bintext in parts.items():
            if name=='word/document.xml':
                bintext=re.sub(rb'<w:shd [^>]+/>',b'',bintext)
            z.writestr(zipfile.ZipInfo(name,date_time=(2026,12,18,0,0,0)),bintext,compress_type=zipfile.ZIP_DEFLATED)
    import journal_layout
    def plain(self,rows):
        size,widths=journal_layout.table_layout(rows)
        self.y+=6
        self.rule(self.y)
        for i,row in enumerate(rows):
            x=journal_layout.LEFT
            for j,(s,width) in enumerate(zip(row,widths)):
                self.label(x+(width-5 if j else 5),self.y+4,s,journal_layout.font(size,False,not i),
                    journal_layout.ACCENT if not i else journal_layout.INK,'right' if j else 'left')
                x+=width
            self.y+=19
            if i==0:
                self.rule(self.y)
        self.rule(self.y)
    journal_layout.Proof.table=plain
    pages=render_pdf(blocks,P/'SPACECLONES.pdf',I/'local/proofs')
    print(pages,flush=True)


if __name__=='__main__':
    build('--text' not in sys.argv)
