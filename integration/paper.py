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
    write('How shared location can mimic a lineage effect in spatial transcriptomics','title')
    h('Abstract')
    sub('Background')
    write('Cells descended from a common ancestor often occupy the same part of a tumour. If gene expression varies across the tissue, a clone may therefore look unusual simply because of where it grew. We asked how often tests detect an apparent lineage effect under these conditions and whether spatial controls retain sensitivity to an added signal.')
    sub('Results')
    write(f'We assigned group labels to cells in real breast tumour sections without altering their measured expression. In each of {count("test","donors")} patients, we formed groups of 100 cells that were either close together or scattered across the section. We then asked whether each group had unusually high or low counts of three immune markers compared with 100 cells drawn at random. At a nominal 5% threshold, this test flagged {geo("compact")}% of compact groups and {geo("scatter")}% of scattered groups. The paired difference was {geo()} percentage points (95% patient bootstrap interval {geo(column="lo")} to {geo(column="hi")}). Most significant compact groups had fewer marker transcripts than expected.')
    write(f'We next moved the first 200 compact groups per patient to other locations on the same tissue map. Comparing each group with its relocated versions reduced the proportion flagged to {perf("Rigid")}% for rigid shifts and {perf("Reflect")}% for shifts with boundary reflection. When two groups had to move together and fit at the new location, only {stat("planned_coverage","p1")}% of pairs could be tested. Even the more widely applicable single-group tests had limited sensitivity. With a cutoff learned from {count("train","donors")} other patients, rigid shifts flagged {perf("Rigid",0,"transferred")}% of groups at baseline and {perf("Rigid",20,"transferred")}% after a simulated 20% increase in marker counts.')
    sub('Conclusions')
    write('Location alone can produce an apparent lineage effect. Spatial controls reduced this risk, although many groups had few alternative locations and modest increases were difficult to detect. Observing the same lineage in different neighbourhoods would help distinguish inherited expression from local influences.')
    write('Keywords    Spatial transcriptomics, lineage tracing, tumour microenvironment, randomization inference, spatial dependence, pseudoreplication','note')

    h('Background')
    write('When cells in a tumour clone share a distinctive expression pattern, how much of that pattern did they inherit? Consider a clone growing along the edge of an immune infiltrate. Its cells may share a regulatory programme inherited from their common ancestor. They may also respond similarly to signals from nearby immune cells, and some transcripts from those neighbours may be assigned to the clone. In breast cancer, genetically distinct clones can occupy territories with different cellular compositions [[Lomakin,Danenberg]]. Distinguishing inheritance from local influences therefore requires an account of what expression would look like if the clone had grown elsewhere.')
    write('Spatial lineage tracing allows researchers to investigate this question by measuring ancestry and expression in the same tissue [[Kinsler,Koblan,Jones,Gao]]. One way to use these measurements is to compare a clone with groups of the same size sampled at random from the section. Each random group draws cells from many neighbourhoods, so local differences tend to average out. A compact clone may lie entirely inside or outside an immune-rich region. In either case its expression can look extreme compared with a reference that mixes the two environments.')
    write('Such a comparison can overstate the evidence for inheritance because it treats cells from different locations as interchangeable. Just as cells from one donor share a biological history [[Zimmerman,Squair,Murphy]], neighbouring cells share local exposures and potential errors in transcript assignment [[Mitchel,Bilous]]. Spatial models and methods that account for contamination address aspects of this dependence [[Ospina,Vasconcelos]]. The SOUR preprint goes further by modelling ancestry and position jointly and showing how one can be mistaken for the other [[Weine]]. For a particular clone, however, an investigator may want to know whether a group of the same shape would look unusual at other locations in the section.')
    write('Moving a group to other locations offers a direct way to make that comparison. In practice, some shapes fit in very few places, and moving cells at a tissue boundary can change the distances between them [[Lotwick,Mrkvicka]]. Related constraints arise when testing expression around a perturbation site [[Lyu]]. Here we examined expression inside the group itself. We kept each tissue map fixed, generated groups with known spatial rules and tested the same groups against different references. This design let us ask how often location alone produced a significant difference, which groups each method could test and whether the methods detected a change we deliberately introduced.')

    methods()
    results()
    interpretation()
    supplement()


def methods():
    h('Methods')
    sub('Study design and biological samples')
    write('We designed a negative control in which group membership could depend on location without causing any change in transcription. We began with the measured coordinates and transcript counts in each section. After defining the eligible cells, we used their positions and a random draw to assign group labels. We call these groups synthetic because we generated the labels. The cells retained their measured expression, their neighbours and any underlying biological relationships. This design lets us measure how often a test detects a difference in the absence of an imposed lineage effect. A significant result can still reflect genuine variation between regions.')
    write('Two earlier implementations of the SPACECLONES protocol motivated the choice of spatial controls. One reflected displaced cells at the boundaries of a rectangle around the tissue (implementation A). The other translated an entire group without reflection and checked whether it fitted at the new location (implementation B). To compare the implementations, we first checked which tissue sections, cells and measurements they shared. We then specified a common experiment before testing additional breast specimens. The earlier results were known when we wrote this internal protocol (Supplementary sections S1 and S7).')
    write('The primary experiment used one Xenium breast tumour section per patient from GSE311609 (GSM9509156–GSM9509172) [[Bilous,S1]]. We took the first run for each patient, excluding technical repeats of patient B1. The first four accessions supplied the training set for choosing thresholds. We reserved the other thirteen patients for evaluation, so a threshold could be tested on patients who played no part in choosing it. Both sets came from the same study.')
    write('We used an expression criterion to define which cells could enter a group. After linking the count matrix to cell positions by barcode, we retained cells with at least one assigned EPCAM or KRT8 transcript. These markers are associated with epithelial cells [[Chen]], but a single transcript gives limited information about cell identity. We therefore checked the composition of the selected population in a separate biopsy with cell annotations.')
    write('To measure local variation within the eligible population, we summed the raw counts of CD4, CD8A and MS4A1 across each group. We selected these genes for their association with immune populations [[Tietscher]] and their availability across assays. None determined which eligible cells joined a group. We retained zero counts and required a nonconstant panel score, all three genes, known coordinates and at least 1000 eligible observations per section. The score measures transcripts assigned to the cells, irrespective of where those transcripts originated.')
    write('Additional tissues allowed us to examine how the assay and the choice of cells affected the comparison. Two serial breast sections from the Janesick study [[Janesick,S2]] supplied the cell annotations. Other sections came from lung Xenium data [[Bilous,S1]] with a dissociated reference [[Dong]], PEtracer mouse tumours [[Koblan,D2]], bead arrays and Slide-tags [[Jones,D4]], CosMx [[Plummer,S4]] and segmented intestinal cells from the BMKMANU S3000 assay [[Gao,D7]]. We retained the original eligibility rules for these descriptive comparisons. Section and assay characteristics are listed in Additional file 1.')

    sub('Constructing compact and scattered groups')
    write('We used two sampling rules to isolate the effect of occupying a small part of a section (Fig. 1). For a scattered group, we drew 100 eligible cells uniformly without replacement. For a compact group, we chose one eligible cell uniformly as the founder and let the group spread from cell to cell. Each cell could reach its six nearest eligible neighbours within three times the median nearest-neighbour distance. We assigned an independent exponential travel time of mean one to each directed link and kept the first 100 cells reached, including the founder.')
    write('To test whether preserving the arrangement of several groups matters, we grew a second compact group on the same section. We retried growth if it stopped short of 100 cells or if the second group overlapped the first, allowing up to 20 attempts per group. We refer to the resulting pair as a field. We scored only the first group so that moving both groups together changed the possible comparison locations while keeping the measured outcome fixed.')
    fig(1,'Sampling the same tissue in four ways','The grey background shows the mean immune-marker count per eligible cell in 60 μm bins, with shading capped at one transcript. Coloured symbols increase in area with group membership. A, cells sampled across the section. B, two disjoint groups grown from separate founders. C, cells selected using the outline of an annotated mouse tumour region. D, the pair in B after a common shift. Each panel shows the first successful example on the first Janesick section. Scale bars, 1 mm.')

    sub('Testing for unusually high or low marker counts')
    write('For each group we asked how often a reference group of the same size had a marker total at least as extreme. If L of B reference totals were at or below the observed value and U were at or above it, the two-sided probability was P = min{1, 2[1 + min(L, U)]/(B + 1)}. We counted a group as significant at P ≤ 0.05 and refer to the fraction of significant groups as the rejection rate. Counting ties in both tails makes this test conservative when observed and reference groups are exchangeable [[Phipson,Hemerik]]. Supplementary section S2 describes the checks on ties, expression scale and alternative statistics.')
    write('The primary comparison used the same unrestricted reference for compact and scattered groups. We generated 1000 groups of each kind in each training and evaluation section and compared each batch of 200 with a fresh set of 999 uniform draws. We calculated the percentage of compact groups that gave significant results and subtracted the corresponding percentage for scattered groups in the same patient. This difference estimates how sampling geometry affects the test when the labels themselves have no effect on expression.')

    sub('Comparing alternative locations')
    write('We compared spatial controls on the first 200 compact fields per patient, using 199 reference draws per test. We chose this smaller design after timing the placement algorithms before scoring expression. We reran unrestricted sampling (N0) at the same resolution to provide a baseline. As a check on calibration, we also drew fresh fields by repeating the exact growth, overlap and retry rules used for the targets (Oracle). A simpler control grew the focal group alone (Regrow). These controls rely on knowing how the synthetic groups were generated.')
    write('The two single-group methods instead used the observed shape to define possible locations. Both placed its centroid at a uniformly chosen eligible cell, using the same sequence of candidate locations. Rigid kept the orientation and shape fixed before matching the translated positions to nearby cells. Reflect folded positions back at the sides of the rectangle enclosing the eligible cells. It then assigned each position to the closest unused cell even when the rectangle contained gaps in the tissue.')
    write('The whole-field method (Field) applied the same displacement and reflection to both groups. We assigned the first group before the second and prohibited reuse of cells across groups. A proposed move had to satisfy distance limits for both groups (Supplementary section S2). Each method had up to 6000 proposals to obtain its 199 references. We defined coverage as the fraction of planned targets with a complete test. An unsuccessful target reduced coverage and contributed no P value. We report rejection both among the targets available to each method and on the subset all methods could test.')

    sub('Measuring sensitivity at comparable baseline error')
    write('We tested sensitivity by adding molecules to the first group in each field. For each cell and marker, we drew an independent Poisson increment with mean equal to a specified fraction of the average count in that cell and its six nearest neighbours. The primary fraction was 20%, with 5%, 10% and 40% as additional doses. Every method received the same increments. A reference group that contained a modified cell inherited its added counts. We kept library sizes and matching variables fixed at their original values.')
    write('We defined detection as the proportion of groups giving a significant result after the addition. This proportion includes groups that were already significant. We therefore counted which groups gained or lost significance and compared detection at three thresholds. The first used the nominal cutoff of 0.05. The second matched baseline rejection to 5% separately in each evaluation patient. The third used a threshold estimated from the training patients and applied unchanged to the evaluation patients. Only the third comparison tested how a fitted threshold transferred to other patients (Supplementary section S5).')

    sub('Uncertainty and calibration criteria')
    write('The patient was the independent unit for the breast benchmark. We averaged outcomes within sections and then within patients, giving each contributing patient equal weight. We estimated percentile intervals from 10000 paired bootstrap samples of patients, keeping all observations from a patient together. We withheld patient intervals for fewer than three contributors. To assess simulation noise separately, we used variation across the five batches of groups within each patient.')
    write('We specified separate criteria for reducing rejection and bringing it close to 5%. For each of Rigid, Reflect and Field, we compared rejection with N0 on identical targets using a two-sided sign test of patient differences, excluding ties and adjusting the three P values by the Holm method [[Holm]]. To assess calibration we used simultaneous 95% intervals for mean rejection with Bonferroni-adjusted bootstrap percentiles. Each method had to place its entire interval within 3–7% and test at least 90% of planned targets in every evaluation patient. Our joint criterion required all three methods to pass. We retained 2–10% as a descriptive range only.')

    sub('Testing the choice of experimental unit')
    write('We used four mouse tumour sections from Perturb-map to examine what happens when investigators assign labels to regions but test individual measurement spots [[Dhainaut,D6,D6Code]]. We divided 13 regions carrying the same general annotation in the Kras and Trp53 (KP) tumour model into sets of four and nine in every possible way. For each division, we compared spot ranks stratified by section [[VanElteren,Liang]], region means by a Welch test and normalized region totals by regression with section intercepts. For each test we recorded the fraction of genes with P < 0.05 and, separately, the number passing Benjamini–Hochberg correction at 5% within that division [[Benjamini]].')
    write('To assess how far these comparisons could support biological interpretation, we examined two contrasts with named annotations. We compared stromal expression between Tgfbr2 and generic KP regions within mice, and immune-marker counts between pathologist-defined immune infiltrate and invasive carcinoma in HER2ST breast sections [[Andersson,HER2ST]]. We evaluated all sign changes of the paired differences across informative animals or patients. Supplementary sections S4 and S6 describe the different panels and eligibility rules for these contrasts.')

    sub('Computational provenance and AI assistance')
    write('We derived separate random streams from the seed 20261218 and task identifiers using SHA-256. We recorded the main design before examining the new expression outcomes and documented later exploratory analyses separately. AI systems designed and implemented the experiments, ran the analyses, checked references, generated figures from numerical results and drafted and revised the manuscript. The internal reviews also used AI. Independent human scientific review remains outstanding.')

def results():
    h('Results')
    sub('A common experiment was needed to compare spatial controls')
    write('The two earlier studies agreed that compact groups often had unusual expression, but they reached different conclusions about the value of moving those groups. Implementation A found no method that met its criteria across the full set of conditions. Implementation B judged rigid shifts approximately calibrated in its pooled comparisons. To determine whether the movement rule explained this difference, we first looked for measurements that both studies had analysed in the same way.')
    write(f'The overlap proved too limited for a direct comparison. The studies analysed {stat("first")} and {stat("second")} sections, including {stat("shared")} shared acquisitions, for a total of {stat("unique")} distinct acquisitions. The eligible cells matched in only {stat("same")} shared sections. Two of those sections contributed marker sums to both studies, but they came from the same Janesick biopsy and the studies used different gene lists. Even on this shared material, the estimates reflected different choices of what to measure (Fig. 2c and Supplementary section S1).')
    write(f'We therefore constructed a common benchmark using {count("all","eligible")} eligible observations across {count("all","sections")} sections and {count("all","platforms")} assay classes (Table 1). Across all sampling rules, including transfers of measured shapes, we generated {count("all","placed")} groups or pairs in {count("all","requests")} attempts. All planned compact and scattered groups in the primary breast experiment could be generated. We could thus compare the two sampling rules in every evaluation patient before asking which groups could be moved.')
    rows=[['Sample','Sections','Eligible','Donors','Use']]
    for key,label,role in [('train','Breast training','Thresholds'),('test','Breast evaluation','Primary test'),
                           ('context','Other sections','Sensitivity'),('all','Total','All assays')]:
        rows.append([label,count(key,'sections'),count(key,'eligible'),count(key,'donors'),role])
    table('Table 1. Tissue sections and biological sources in the sampling experiment',rows)
    write(f'Eligible observations are cells, nuclei or beads, depending on the assay. The donor column counts identifiable individuals. The {count("all","unresolved")} sections of uncertain origin contributed only to descriptive comparisons. These totals exclude tissue used solely to supply group outlines or to evaluate regional contrasts.','note')

    sub('Neighbouring cells varied together, widening the range of group totals')
    def example(generator, column, code, units=None):
        return get('m1',column,code,units,donor='B1',rule='base',size=100,feature='panel',
                   test='T2',generator=generator)
    write(f'The clearest illustration of the effect of spatial sampling came from patient B1. Groups of 100 neighbouring cells averaged {example("compact","observed","p1","molecules per 100 cells")} marker transcripts and scattered groups averaged {example("scatter","observed","p1","molecules per 100 cells")}. Despite these similar means, the totals varied far more among compact groups. Their variance was {example("compact","variance_ratio","2")} times the variance expected under uniform sampling. For scattered groups the ratio was {example("scatter","variance_ratio","2")}. As a result, the uniform reference classified {example("compact","rejected","n")} of {example("compact","placed","n")} compact groups as unusual, compared with {example("scatter","rejected","n")} of {example("scatter","placed","n")} scattered groups.')
    write(f'Compact groups were more likely than scattered groups to give significant results in all {get("precision","positive","n")} evaluation patients (Fig. 2a). Of {get("direction/m1","tested","n",split="test",generator="compact")} groups of each kind, {get("direction/m1","rejected","n",split="test",generator="compact")} compact groups ({geo("compact")}%) and {get("direction/m1","rejected","n",split="test",generator="scatter")} scattered groups ({geo("scatter")}%) gave significant results. The mean paired difference was {geo()} percentage points (95% bootstrap interval {geo(column="lo")} to {geo(column="hi")}). When we omitted one patient at a time, the estimates ranged from {stat("leave_lo","p1")} to {stat("leave_hi","p1")} points. The effect was less consistent in the other tissues, including sections where both rates were close to zero (Fig. 2b).')
    fig(2,'Compact groups more often had unusual marker totals in the breast cohort','A, each line joins the two rejection rates for one evaluation patient, ordered by their difference. B, each line represents a section from the additional tissues. The first three rows are bead arrays. S2 denotes the Janesick biopsy. C, the earlier studies used different gene panels, group definitions and denominators. A and B on the horizontal axis identify the implementations described in Methods. Dashed lines mark 5%.')
    write(f'Most significant compact groups had fewer marker transcripts than the section-wide reference predicted. Deficits accounted for {get("direction/m1","lower","n",split="test",generator="compact")} significant results ({get("direction/m1","lower_share",split="test",generator="compact")}%), compared with {get("direction/m1","upper","n",split="test",generator="compact")} excesses. A deficit can arise when a group falls entirely in an area with low marker counts. Such local sampling was common. On average, {geo("compact",metric="same")}% of nearest-neighbour links from compact groups stayed inside the group. Across patients, the variance of marker totals relative to uniform sampling averaged {geo("compact",metric="variance_ratio",code="2")} for compact groups and {geo("scatter",metric="variance_ratio",code="2")} for scattered groups. One possible explanation was that some areas yielded fewer transcripts of every kind.')

    sub('Transcript abundance and cell composition shaped the apparent differences')
    write(f'The effect of sampling nearby cells extended beyond the three immune markers (Fig. 3a). For the individual markers the gap in rejection was {geo(f="CD4")} percentage points for CD4, {geo(f="CD8A")} for CD8A and {geo(f="MS4A1")} for MS4A1. For the total number of measured transcripts across all genes it reached {geo(f="depth")} points. Yet expressing each cell’s marker count as a fraction of its total count reduced the original {geo()}-point gap only to {geo(f="normalized")} points. Differences in measurement depth alone therefore seemed unlikely to explain the result.')
    write(f'To separate the contribution of transcript abundance from that of local marker distribution, we shuffled marker scores among cells with similar total counts in each section. This preserved broad differences in measurement depth while disrupting the spatial arrangement of the marker scores. The gap fell to {geo(f="shuffled")} percentage points. Simply matching the reference cells by depth and by which epithelial markers were detected still left {probe("DepthGate")}% of compact groups significant. Together these checks point to spatial variation in the marker counts beyond what these broad categories capture.')
    write(f'Cell annotations from the separate Janesick biopsy revealed one way in which that variation could arise. In its two serial sections, the EPCAM or KRT8 rule retained {get("eligibility/composition","fraction_of_class_cells",section="S2/GSM7780153",level="membership",stratum="positive",label="historical_set")}% and {get("eligibility/composition","fraction_of_class_cells",section="S2/GSM7780154",level="membership",stratum="positive",label="historical_set")}% of cells annotated as malignant. Yet cells outside that annotation accounted for {S2comp(3,"fraction_of_gate_panel")}% and {S2comp(4,"fraction_of_gate_panel")}% of all immune-marker transcripts among the selected cells. Cells annotated as immune contributed {get("eligibility/composition","fraction_of_gate_panel",section="S2/GSM7780153",level="broad",stratum="positive",label="immune")}% and {get("eligibility/composition","fraction_of_gate_panel",section="S2/GSM7780154",level="broad",stratum="positive",label="immune")}%, respectively. Thus a rule that retained nearly all malignant cells also admitted other cells carrying most of the measured signal.')
    write(f'Changing the eligible population in this biopsy changed the outcome of the test (Fig. 3b,c). Among annotated malignant cells, {m1(3)}% and {m1(4)}% of compact groups were significant. The corresponding rates were {m1(3,rule="epithelial")}% and {m1(4,rule="epithelial")}% under the expression rule and {m1(3,rule="expanded")}% and {m1(4,rule="expanded")}% across all cells. Counting only transcripts overlapping nuclei in the malignant set lowered the rates to {m1(3,"nuclear")}% and {m1(4,"nuclear")}%. This restriction also removes cytoplasmic transcripts and reduces depth, so the change cannot tell us how many molecules were assigned to the wrong cell.')
    fig(3,'Cell selection and counting rules change the frequency of significant results','A, mean rejection and 95% patient bootstrap intervals in the evaluation cohort. Fraction divides each cell’s marker count by its library size. Shuffled redistributes scores within depth deciles. B, compact groups drawn from malignant cells, cells selected by EPCAM or KRT8, or all cells in the Janesick biopsy. C, comparison of whole-cell and nuclear counts among annotated malignant cells. Colours in B and C distinguish the two sections of this biopsy.')

    sub('Moving a single group brought mean rejection close to 5%')
    write(f'If neighbouring cells tend to have similar counts, other compact groups might provide a more informative comparison. We tested this possibility by keeping each target group fixed and varying how we sampled its reference groups. For the first 200 compact groups in each evaluation patient ({stat("test_planned")} in total), unrestricted sampling gave {perf("N0")}% significant results with 199 reference draws per test. When the reference groups grew by the same rules as the targets, this proportion fell to {perf("Oracle")}%. Knowing the growth process therefore provided a benchmark for methods that could use only the observed shape (Fig. 4).')
    write(f'Both single-group methods approached this benchmark and could test every target. Mean rejection was {dh("Rigid","baseline")}% for rigid translation (simultaneous 95% interval {dh("Rigid","low")}–{dh("Rigid","high")}%) and {dh("Reflect","baseline")}% for reflection ({dh("Reflect","low")}–{dh("Reflect","high")}%). Both intervals lay within the prespecified 3–7% range. The individual patient estimates fell inside that range for {flow("within_3_7","Rigid")} patients with Rigid and {flow("within_3_7","Reflect")} with Reflect. The two procedures thus performed similarly on identical targets, despite the different assessments in the earlier studies.')

    sub('Requiring both groups to fit excluded entire patients')
    write(f'A more restrictive comparison required the second group to move with the first. Only {stat("test_usable")} of {stat("test_planned")} pairs ({stat("planned_coverage","p1")}%) could be moved often enough to complete the test. Only {stat("application")} patients reached the required 90% coverage, and in {stat("zero_fields")} others Field could not complete a single test. Among the {dh("Field","donors","n")} patients with any results, mean rejection was {perf("Field")}% (simultaneous 95% interval {dh("Field","low")}–{dh("Field","high")}%) and reached {perf("Field",col="worst_high")}% in one patient. The upper confidence limit exceeded 7%. Field therefore failed both criteria, and the three methods did not jointly qualify.')
    fig(4,'Patient averages conceal differences in how often a test is possible','A, entries show the percentage of significant results among completed tests for each evaluation patient. An asterisk indicates coverage below 90%. A dash indicates that no test was possible. B, the percentage of the 200 planned pairs per patient for which Field obtained all 199 references. The dotted line marks the coverage requirement. Each other method shown completed all tests.')
    write(f'Did Field exclude the pairs most likely to appear unusual under unrestricted sampling? When we counted each pair once, unrestricted sampling flagged {sel_rate(True)}% of the testable pairs and {sel_rate(False)}% of the excluded pairs. The pairs that Field retained were therefore slightly more likely to be significant. Giving patients equal weight, as in the main analysis, brought the unrestricted rate on the retained pairs to {perf("N0",scope="common")}%. All three shifts reduced rejection relative to unrestricted sampling on their respective sets of testable groups (largest Holm-adjusted P = {dh("Field","holm","4")}, Table S4). This consistent reduction alone could not establish calibration.')
    write(f'To see why Field lost so many pairs, we separated the act of moving two groups together from the requirement that both fit. In {stat("vector_checks")} follow-up pairs, moving both groups without distance limits reproduced every result from Reflect because we assigned cells to the focal group before placing the second group. Applying the distance limits to the focal group alone left {fit_stat("focal","tested","n")} pairs testable. Applying them to both groups left {fit_stat("field","tested","n")}. Among those same pairs, mean rejection was {fit_stat("unfiltered","mean","p2","common")}% without limits, {fit_stat("focal","mean","p2","common")}% with limits on the first group and {fit_stat("field","mean","p2","common")}% with limits on both. The distance rule thus selected both the pairs we could test and the locations we could use as controls.')

    sub('Adding marker transcripts erased some apparent differences')
    write(f'Adding transcripts to a group with unusually low counts can bring its total closer to the section average. To understand how often this happened, we traced each group through the experiment with a simulated 20% increase based on local marker abundance. The mean realised increase was {stat("realized","p1")}% across patients. The simulation added an average of {get("direction/injection_summary","actual_added","1","molecules per group",split="test")} molecules per group and added none to {stat("zero_injection")} groups. The effect of these additions depended on where each group started in the reference distribution.')
    write(f'Under unrestricted sampling, {move_stat("N0","losses")} groups lost significance because an initial deficit became less extreme, while {move_stat("N0","gains")} groups acquired a significant excess. Consequently, the percentage of significant groups fell from {perf("N0")}% to {perf("N0",20)}% after the addition (Fig. 5a). Rigid shifts showed the opposite pattern. They identified {move_stat("Rigid","gains")} newly significant groups and lost {move_stat("Rigid","losses")} of the initial {move_stat("Rigid","baseline")}, leaving {move_stat("Rigid","post")} significant groups after the addition. Thus a high proportion of significant tests after an increase can reflect a high starting rate. To compare sensitivity fairly, we needed to account for that starting rate.')

    sub('At comparable error rates, the added signal was difficult to detect')
    write(f'We first matched the methods at 5% baseline rejection within each patient. With this adjustment, the 20% addition yielded {perf("Rigid",20,"matched")}% detection for Rigid and {perf("Reflect",20,"matched")}% for Reflect. Even the reference that reproduced the growth process reached only {perf("Oracle",20,"matched")}%. The limited increase above baseline therefore persisted when the correct sampling process was known (Table 2).')
    rows=[['Reference','Tested','Before','After','Matched','Transfer 0%','Transfer +20%']]
    for name in ['N0','N0z','Regrow','Oracle','Rigid','Reflect','Field']:
        rows.append([name,flow('usable',name),perf(name),perf(name,20),perf(name,20,'matched'),
                     perf(name,0,'transferred'),perf(name,20,'transferred')])
    table('Table 2. Detection of a simulated 20% increase under three threshold rules',rows)
    write('Tested gives the number of groups with complete results. All other columns are percentages averaged over patients with results. Before and After use the nominal 0.05 cutoff. Matched shows detection at 5% baseline rejection within each patient. The two Transfer columns apply a threshold learned from other patients to baseline and modified counts, respectively. Table S3 restricts all methods to the same groups. N0z uses a normal approximation to unrestricted sampling.','note')
    write(f'Matching the error rate within a patient requires knowing that patient’s baseline. To ask how the same methods would perform without that information, we learned thresholds from the four training patients (Fig. 5b). In the evaluation patients, Rigid gave {perf("Rigid",0,"transferred")}% baseline rejection (95% interval {perf("Rigid",0,"transferred",col="lo")}–{perf("Rigid",0,"transferred",col="hi")}%) and {perf("Rigid",20,"transferred")}% detection ({perf("Rigid",20,"transferred",col="lo")}–{perf("Rigid",20,"transferred",col="hi")}%). Reflect gave {perf("Reflect",0,"transferred")}% ({perf("Reflect",0,"transferred",col="lo")}–{perf("Reflect",0,"transferred",col="hi")}%) and {perf("Reflect",20,"transferred")}% ({perf("Reflect",20,"transferred",col="lo")}–{perf("Reflect",20,"transferred",col="hi")}%), respectively. These intervals describe variation among evaluation patients with the training set held fixed.')
    write(f'For Field, the shortage of feasible locations also limited training. Only {stat("train_positive")} patients contributed usable pairs, with {stat("train_min")} pair from one and {stat("train_max")} from the other. Equal patient weighting gave a single pair half the influence on the threshold. In the evaluation patients that threshold produced {perf("Field",20,"transferred")}% detection, but it already flagged {perf("Field",0,"transferred")}% of groups before any counts were added. The higher detection rate therefore came with a higher baseline error rate.')
    fig(5,'Detection depends on how baseline rejection is controlled','A and B, open circles show rejection before adding transcripts and diamonds show rejection afterwards. A uses the nominal cutoff. B transfers a threshold from the training patients. Both panels include all groups testable by the indicated method. C, mean detection when the baseline rate is matched within each evaluation patient on groups testable by all methods. The diagonal marks equal baseline and post-addition rates. The three panels have different horizontal scales.')

    regional_results()


def sel_rate(status):
    return get('selection_total','rate',method='N0',status=status)


def fit_stat(m,col,code,support='available'):
    return get('fit_summary',col,code,support=support,method=m)

def regional_results():
    sub('The unit of replication changed which genes appeared to differ')
    write(f'The breast experiment showed how sampling a neighbourhood can make a group appear unusual. The mouse sections allowed us to ask a related question. If a label applies to a whole region, how much evidence for a difference comes from measuring many spots in that region? Perturb-map supplied {stat("region_sections")} sections from {stat("mice")} mice, with {stat("min_spots")}–{stat("max_spots")} eligible tumour spots per section. This fell below the original threshold of 1000, so we used the sections for a separate analysis of replication.')
    write(f'We began with regions carrying the same general KP annotation and assigned arbitrary labels to sets of four and nine regions. Across {reg("section_rank","splits","n")} ways of dividing these regions, a test that ranked spots within sections identified an average of {reg("section_rank",code="p2")}% of {reg("section_rank","genes","n")} genes as significant. Comparing the same groups using one mean per region reduced that fraction to {reg("region_welch",code="p2")}%. After correction for multiple testing, the median number of discoveries per division fell from {reg("section_rank","median","n")} to {reg("region_welch","median","n")} (Fig. 6a,b). Every division reused the same animals and the same tissue.')
    write(f'The discrepancy largely disappeared when we shuffled spots among regions within each section. With this local structure disrupted, the stratified spot test identified {reg("section_rank",layout="shuffle")}% of genes. The original annotation procedure had used expression itself to define regions, so we also constructed patches of matching size without consulting the marker counts. The fraction was {reg("section_rank",layout="kp_support")}% when we placed patches within the original KP areas and {reg("section_rank",layout="tissue")}% when we allowed placement across annotated tissue (Fig. 6c). Restricting placement to the original areas retained some of the original selection, while expanding it also changed the cell populations available for sampling.')
    def budget(col,e,code="p1"):
        return get('regions/tables/r3_budget',col,code,budget=2000,platform='Xenium',unit='clone',effect=e)
    write(f'Would sampling more groups help if the total number of cells stayed fixed? A separate simulation in study B distributed 2000 cells per arm in each of {budget("paired_sections",.2,"n")} human Xenium sections. After a 20% increase, a Welch test on group means detected a difference in {budget("many_rate",.2)}% of gene tests with 20 groups of 100 cells and {budget("few_rate",.2)}% with five groups of 400. Baseline rates were {budget("many_rate",0)}% and {budget("few_rate",0)}%, respectively (Fig. 6d). Sampling more disjoint groups improved detection in these sections without increasing the number of independent donors.')
    fig(6,'Testing spots and testing regions give different answers on the same tissue','A and B, cumulative fractions of the 715 divisions of KP regions at or below each fraction of significant genes or number of discoveries. The horizontal scale in B becomes logarithmic above one discovery. The model with section effects could estimate 714 divisions. C, annotated regions, shuffled spots and patches placed within KP areas (1) or across annotated tissue (2). D, mean percentage of significant gene tests across sections, with 2000 cells per arm per section allocated to either 20 or five groups. Reference lines mark 5% in A and C.')

    sub('Few animals contributed independent evidence for a stromal response')
    write(f'The mouse data illustrate why even well-defined regional contrasts require independent animals. In the {get("regions/tables/annotation_panel","contributing_mice","n",observed=True)} mice with Tgfbr2 and generic KP regions in the same section, stromal scores were higher in Tgfbr2 regions by {get("regions/tables/annotation_panel","mouse_4","2","log units",observed=True)} and {get("regions/tables/annotation_panel","mouse_7","2","log units",observed=True)} log units. The mean paired difference was {get("regions/tables/annotation_panel","panel_difference","2","log units",observed=True)}. With only two independent differences, even complete agreement in direction gave a two-sided sign-flip P value of {get("regions/tables/annotation_panel","panel_sign_p","2","P value",observed=True)}. Collecting more spots in those sections would leave this limit unchanged.')
    write(f'An independent set of pathology annotations allowed us to return to the immune markers in breast tissue. In HER2ST, immune infiltrates had higher marker counts than invasive carcinoma in {get("pathology_summary","higher","n",minimum=1)} of {get("pathology_summary","donors","n",minimum=1)} informative patients. The mean difference was {get("pathology_summary","mean","2","molecules per 10000",minimum=1)} transcripts per 10000 molecules (two-sided P = {get("pathology_summary","p","3","P value",minimum=1)}). The evidence for regional enrichment was inconclusive. In both examples, the absence of an independently established lineage effect limited what we could learn about biological sensitivity.')


def interpretation():
    h('Discussion')
    write('A group of neighbouring cells can look transcriptionally unusual even when its label has no influence on the expression of any cell. In the breast sections, the reason was apparent in the distribution of marker counts. Scattered samples repeatedly mixed neighbourhoods with high and low counts, so their totals clustered around the section average. Compact samples varied much more from place to place. A test calibrated to the narrow distribution of scattered totals consequently identified many ordinary neighbourhoods as exceptional.')
    write('The direction of these differences matters for biological interpretation. An investigator looking for an immune-rich clone might anticipate an excess of immune markers. Most significant groups in our experiment showed a deficit. A compact group can miss an immune-rich area entirely, even when that area contributes substantially to the section average. Such a deficit might motivate a hypothesis about immune exclusion, but the same observation arose here from the choice of cells used for comparison. An experiment that adds marker transcripts to these groups can even remove the initial evidence for a difference.')

    sub('What a spatial control can establish')
    write('Rigid and reflected shifts gave similar mean rejection rates when we tested them on identical groups. Why, then, had the earlier studies reached different conclusions? The two studies used different gene panels, tolerated different numbers of failed moves and judged success across different combinations of tissues and shapes. One study also compared detection after matching baseline error. Within that study, changing the error criterion alone reversed the ordering of two methods. A recommendation therefore depends on which targets enter the comparison and how error is measured.')
    write('The whole-field experiment shows why the set of testable targets deserves biological scrutiny. A location may be suitable for one group but unsuitable for a second group that has to move with it. As the number of allowable moves shrinks, the reference increasingly represents a restricted part of the tissue. Some patients disappear from the analysis altogether. A low rejection rate among the remaining groups gives little guidance about a clone in a patient for whom too few moves were possible to complete a test.')
    write('Even a reference that exactly reproduced the simulated growth process detected few of the imposed increases. The added counts depended on local abundance, so a group in a marker-poor neighbourhood could receive very few additional molecules. The two-sided test also counted deficits that persisted after the increase. These features limit what this experiment can say about power for other responses. A coordinated change across many abundant genes or a change in the proportion of cells expressing a marker would require its own sensitivity analysis.')

    sub('Implications for experimental design')
    write('The biological question determines which comparison is informative. If the aim is to describe a clone’s neighbourhood, the difference between that neighbourhood and the rest of the tumour may itself be of interest. If the aim is to attribute a transcriptional state to ancestry, the comparison must allow location and ancestry to vary separately. Spatial mixed models, resampling methods and joint models of lineage and position offer complementary ways to use such variation [[Ospina,Vasconcelos,Khatri,Weine]]. Where a single lineage occupies a unique niche, the data provide little direct evidence about how that lineage would behave elsewhere.')
    write('A study designed to distinguish ancestry from place should therefore seek overlap between lineages and tissue compartments. Observing several independently barcoded lineages within each compartment allows comparisons at similar locations. Finding members of the same lineage in different compartments then permits a complementary comparison across environments. For an assigned perturbation, repeating the intervention in independent animals with matched controls serves a related purpose. Each design makes clear which observations supply independent evidence and where a comparison is missing.')
    write('Investigators can evaluate a spatial control before interpreting a lineage contrast. On each representative tissue map, they can generate compact and scattered groups under plausible growth rules and record how often the proposed test rejects in the absence of an imposed effect. They can then add a biologically relevant change and count which groups gain or lose significance. Reporting these results alongside the number of feasible locations and patients with no complete tests lets readers judge both sensitivity and the population to which the comparison applies.')

    sub('Limits of inference')
    write('The main estimates describe a particular breast assay, a permissive epithelial marker rule and a three-gene score. The annotated biopsy showed that cells outside the malignant population can supply much of this score. We could not determine the corresponding proportions in the evaluation patients or separate genuine transcription, local cell composition and errors in molecule assignment. The less consistent results in other tissues further limit extrapolation of the breast estimates to other assays.')
    write('The simulated groups also represent a limited range of growth patterns. The graph describes how nearby cells enter a group, and a rectangle approximates a tissue boundary that may contain holes or disconnected islands. Two groups are the simplest case in which a shared movement can constrain their relative positions. Larger fields and growth restricted to anatomical compartments may behave differently. Thresholds learned from four patients in the same study leave transfer to another laboratory unresolved.')
    write('The rejection rates in this benchmark cannot tell us what fraction of published lineage associations are false. We reproduced the published spatial coefficients in PEtracer after matching the source population, yet the published values themselves failed the ranking check in our original protocol (Supplementary section S6). Without that check and a validated correction for the relevant biological setting, we cannot estimate how many reported lineage associations would change.')

    h('Conclusions')
    write('A clone samples a location as well as a lineage. In the breast tissue benchmark, moving individual groups to alternative locations brought average rejection close to 5%, but modest changes in expression remained difficult to detect. Requiring two groups to move together also excluded many potential comparisons. The strongest evidence for inheritance will come from studies in which different lineages share neighbourhoods and individual lineages span more than one environment.')

    h('List of abbreviations')
    write('BH, Benjamini–Hochberg. KP, Kras and Trp53 mouse lung tumour model. N0, unrestricted sampling. N0z, normal approximation to unrestricted sampling. ROC, receiver operating characteristic. S2, Janesick breast biopsy series. WPRE, woodchuck hepatitis virus posttranscriptional regulatory element.')
    h('Declarations')
    sub('Ethics approval and consent to participate')
    write('This secondary analysis used publicly available processed data. The original studies describe the oversight of sample collection. The present analysis involved no recruitment, animal procedures or collection of identifying information. We make no claim of a separate institutional determination for this secondary use.')
    sub('Consent for publication')
    write('The article contains no personally identifying information or individual clinical images.')
    sub('Availability of data and materials')
    write('The original providers host the expression data. Additional file 1 lists accessions, source links, checksums and instructions for reconstructing the benchmark. The companion repository contains the analysis code, aggregate results, figure sources and numerical evidence ledger. Anyone redistributing these materials should first check the terms of the individual data and software providers.')
    sub('Competing interests')
    write('The investigators responsible for a submission must declare any competing interests. This anonymous version makes no declaration on their behalf.')
    sub('Funding')
    write('Funding sources and sponsor roles remain to be confirmed by the responsible investigators.')
    sub('Authors’ contributions')
    write('This anonymous version attributes no individual contributions. The responsible investigators must establish authorship and contributions before submission.')
    sub('Acknowledgements and AI disclosure')
    write('We thank the investigators who made the source data and analysis resources available. AI assistance covered study design, programming, statistical analysis, figure production, drafting, revision and internal review. The analysis and interpretation await independent scientific evaluation.')
    h('Additional material')
    write('Additional file 1 (ZIP). Numerical evidence and reproduction guide. The archive contains the source tables in CSV format, the data underlying each figure, a ledger linking reported numbers to individual rows, and instructions for reconstructing the analyses. The supplementary methods and results follow below.')

def supplement():
    h('Supplementary methods and results')
    sub('S1. Why the earlier studies assessed spatial correction differently')
    write(f'We traced {stat("registry")} entries in the two earlier studies to their source files or manuscript text and reconstructed {stat("headlines")} reported estimates and counts. We kept each study’s original denominators so that differences in the underlying experiments would remain visible. Table S1 shows why the unit of measurement matters even before comparing spatial corrections. A sum of markers from a neighbouring cell type and an individual gene from that panel can give very different rejection rates on the same assay.')
    rows=[['Study','Assay','Significant','Tests','Sum (%)','Gene (%)']]
    for history,lab,k,j in [('A','MERFISH',6,5),('A','Slide-tags',8,7),('A','Xenium',10,9),
        ('B','Visium',2,None),('B','Xenium',3,None),('B','bead array',4,None)]:
        gene=hist(j) if j else get('audit/reconciliation','estimate',study='Claude',metric='foreign_rejection',stratum=lab)
        rows.append([history,lab,hist(k,'numerator','n'),hist(k,'denominator','n'),hist(k),gene])
    table('Table S1. Rejection rates for marker sums and individual genes in the earlier studies',rows)
    write('Significant and Tests count comparisons of one group with one marker sum. Gene uses the separate denominators for individual genes in audit/reconciliation.csv in Additional file 1. In A, the MERFISH sections shared one mouse and the Slide-tags sections shared another. A included lung tissue in the Xenium summary. B used two breast sections and included SUMMIT in the bead-array comparison [[Bracht,D5]]. The percentages retain the original weighting.','note')

    write(f'The studies differed in how they reproduced the shape of a group. A transferred an exact number of cells using physical coordinates. B scaled a template to the local spacing of the recipient tissue and transferred every point. The {stat("tpl_count")} annotated templates in its larger class, labelled 100, actually contained {stat("tpl_min")}–{stat("tpl_max")} spots. Consequently, matching groups by the nominal size alone would have left systematic differences in the number of observations contributing to each score.')
    write('The score and the definition of an extreme result differed as well. A formed marker sums from the released counts and chose a test by section. B used absolute deviations of transformed scores. The marker lists and definitions of neighbouring cell types also differed. To isolate the consequences of the statistical choices, we applied both tail rules to the same newly generated groups in the Janesick biopsy.')
    def processed(s,method,transform='raw'):
        return get('preprocess','rate',section='S2/GSM778015'+str(s),method=method,
                   transform=transform,generator='compact',B=999)
    write(f'With 999 uniform reference draws, testing the absolute distance of the raw marker sum from its expectation flagged {processed(3,"absolute")}% and {processed(4,"absolute")}% of compact groups in the two sections. Doubling the smaller inclusive tail probability on the same raw scores gave {processed(3,"inclusive")}% and {processed(4,"inclusive")}%. Keeping the absolute-deviation rule but applying log1p to the depth-scaled sum gave {processed(3,"absolute","log_after_sum")}% and {processed(4,"absolute","log_after_sum")}%. Thus changing the tail rule alone could move the estimate within a section. These comparisons cannot apportion the original discrepancy among the many choices that differed simultaneously.')

    write(f'The studies also used different standards for judging a correction. A required a complete set of comparisons across assays and departures from the assumed growth process. Its reflected method completed {hist(14,code="n")} of {hist(13,code="n")} settings. Of the completed settings, {hist(15,code="n")} fell within the 3–7% range and {hist(16,code="n")} fell below 2%. B allowed the rigid method to proceed with fewer reference draws and judged pooled rates of {hist(11,code="p2")}–{hist(12,code="p2")}% approximately calibrated. Neither method moved multiple groups together as envisaged in the original protocol.')
    write(f'The choice of which groups to retain changed the comparison even within A. On the {stat("historical_pair")} groups testable by both reflected and unrestricted sampling, baseline rejection was {hist(34)}% and {hist(35)}%, respectively. Restricting the comparison to {stat("historical_common")} groups testable by all five methods changed those rates to {hist(38)}% and {hist(39)}%. The change in the unrestricted rate shows how deleting incomplete cases can change the reference against which a correction is judged.')
    write(f'Comparing sensitivity introduced a further difference in denominators. In A, the paired baseline rates used {hist(34,"denominator","n")} tests on genes passing the original filters. After counts were added, the corresponding percentages were {hist(36)}% and {hist(37)}%, based on {hist(36,"denominator","n")} tests of 50 sampled genes classified as intrinsic to the target cells. Subtracting these percentages from the baseline rates would combine a change in expression with a change in the genes tested.')
    write(f'In B, matching the error rate reversed the apparent ranking of two methods. In its growth simulation with a 20% increase, rigid relocation detected {hist(26)}% of cases and the normal approximation to unrestricted sampling detected {hist(23)}% at nominal thresholds. The corresponding baseline rates were {hist(25)}% and {hist(22)}%. When B compared them at the same empirical error rate, detection was {hist(27)}% and {hist(24)}%, respectively. In a separate template experiment, the nominal denominator included failed rigid tests as negative results, whereas the empirical curve omitted missing probabilities. The archive retains summary rates and a coarse curve but lacks the group memberships and individual probabilities required for a paired reconstruction. This is why the main experiment used newly generated groups.')

    sub('S2. How the reference groups were constructed and scored')
    write('We measured distances in units of the median distance from each eligible cell to its nearest eligible neighbour in that section. For Rigid, we checked the distance from each translated position to the closest eligible cell before allocating cells uniquely. We discarded a translation if more than 10% of positions were farther than two units from any eligible cell. For an accepted proposal, we allocated cells in order of increasing initial distance, always choosing the nearest unused cell. The distance at final assignment could therefore exceed the distance used for screening.')
    write('For Reflect and Field, we set the lower coordinate bound to zero and folded each coordinate x into its interval of width w using w − |(x mod 2w) − w|. We allocated cells in group membership order, using row index to break equal-distance ties. Field checked the distances after unique assignment. It rejected a proposed shift if any distance exceeded six units or if more than 10% exceeded two units in either group. For every method, a spatial grid bounded the search for the nearest unused cell. We recorded collisions, displacements, changes in radius and spacing, overlap and contacts between groups.')
    write('The reference draws for the correction experiment differed in how they could be reused. For N0, Regrow and Oracle we generated separate sets of 199 reference groups per section and scenario and used each set across the corresponding targets. N0z used the N0 draws to estimate the root mean square deviation from the expected uniform total and evaluated a two-sided normal tail. The relocation methods instead used a separate set of proposals for each observed shape. They shared candidate locations for that shape but could accept different subsets. An additional version of Rigid allowed the historical minimum of 99 draws. It gave the same primary results because every focal group received all 199 draws.')
    write('Exploratory controls asked whether orientation or proximity to a particular cell changed the comparison. One control rotated the group by a uniform random angle before translation and checked the proportion of distant assignments. Another paired each cell with an unused control, favouring similar depth deciles and then proximity among up to 300 neighbours within 20 distance units. Independent fair coin flips exchanged members of each pair. The latter test assumes that either member of a pair could have been selected. We used the first 60 targets in each Janesick section and in training patient B17 and evaluation patient B2 for these controls.')
    write(f'Ties were a potential source of conservative tests because several groups could have the same total count. Assigning the observed total a uniformly random rank among tied totals gave {geo("compact",metric="randomized")}% rejection for compact groups and {geo("scatter",metric="randomized")}% for scattered groups. The large gap therefore persisted when ties were resolved at random. The Monte Carlo standard error of the original paired difference across patients was {get("precision","mc_se","p2","percentage points")} percentage points. Additional file 1 also reports a tie-corrected normal approximation to the Wilcoxon rank sum.')
    write('We varied the score to assess how library size and cell identity influenced the results. For the fraction score, we divided the marker count in each cell by its total transcript count and summed these fractions over the group. The log score summed log1p counts after scaling each marker to the median positive library size. We used CLDN4 as an epithelial comparator where available and otherwise used EPCAM, which also entered the eligibility rule. For the shuffle control, we grouped cells by section, recorded cell type and depth decile, then permuted marker scores once within each stratum. The new breast sections lacked an independent type annotation, so only depth constrained this shuffle. In the Janesick sections the nuclear score counted transcripts overlapping nuclei at quality score ≥20.')

    sub('S3. When a group could be placed or moved')
    write('Failure to generate a target and failure to move an existing target have different consequences. The former changes the set of groups that enter the experiment. To track these losses, we recorded every attempt and hashed the sorted cell indices in each successful group. Table S2 includes requests for which no template of the required size existed. We retained these in the planned totals, even though no expression comparison was possible.')
    write('For the shape transfers, we chose the smallest clade meeting the requested size in each of two PEtracer mice and the two smallest suitable Perturb-map annotations. We sampled the requested number of points, centred them in units of the original tissue spacing, rotated the outline and tried up to 200 recipient locations. A placement failed if more than 10% of assignments exceeded two recipient distance units. Other tests moved a quarter of the group to unused sites within ten units or exchanged 10% of boundary members for unused neighbouring sites. The additional tissue comparisons generally used 200 targets and 199 reference draws per condition.')
    rows=[['Generator','Size','Failure','Attempts lost']]
    for r in data('failures').query("status!='ok'").itertuples():
        rows.append([r.generator,str(r.size),r.status.replace('_',' '),
            get('failures','attempts','n',generator=r.generator,size=r.size,status=r.status)])
    table('Table S2. Target groups that could not be generated',rows)
    write('M2 and M3 identify source mice. KP0 and KP1 identify annotated outlines. Template size means no outline of sufficient size was available. Template fit means none of the proposed locations met the distance limit. Component and joint fit indicate incomplete growth of the first or second group. No neighbours indicates insufficient replacements.','note')

    write(f'Even a successfully generated pair could be difficult to move. Across the evaluation sections Field proposed {stat("proposals")} displacements. The first recorded reason for failure was an individual distance above six units for {stat("holes")} proposals and too many distances above two units for {stat("post_far")}. The {stat("returned")} accepted moves include those from pairs that never accumulated enough moves for a complete test. Among pairs with complete tests, Field and Reflect disagreed on {get("selection_total","changes","n",method="Field",status=True)} significance decisions.')
    write(f'The advantage of sharing a displacement was greater preservation of the spacing between groups. Without a distance filter, a shared displacement changed the distance between group centres by an average of {stress("Loose","spacing_change")}% in absolute relative terms. Independent displacements changed it by {stress("Independent","spacing_change")}%. The independent moves also permitted groups to overlap, which occurred in {stress("Independent","overlap")}% of proposed fields. Because both the displacement and overlap rules changed, we cannot attribute the entire difference to the shared displacement.')
    write(f'We tested sensitivity to the location of the founding cells by restricting them to the half of eligible sites nearest a rectangular boundary. Under this rule, unrestricted sampling gave {stress("N0")}% rejection, compared with {stress("Rigid")}% for Rigid and {stress("Reflect")}% for Reflect. Repeating the altered growth process for the references gave {stress("EdgeOracle")}%. This exploratory restriction probes a change in spatial sampling. A rectangular boundary need not coincide with a biological margin.')

    sub('S4. How section, region and animal labels constrain the comparison')
    write('The four GSE193460 sections represented mouse 4 twice and mice 5 and 7 once. We retained whole nonperipheral tumour annotations spanning at least ten spots. Some generic KP annotations extended across disconnected areas. The original analysis used k-means clustering, detection of WPRE and Leiden clustering before assigning phenotypes. Protein barcode imaging on adjacent sections informed those assignments [[Dhainaut,D6Code]]. We could therefore recover the annotated regions, but we could not independently verify every spot’s genotype or establish that each annotation corresponded to a distinct lesion.')
    write('We tested genes detected in at least 10% of generic KP spots in every section. For the spot ranks and region means, we rescaled counts to the median positive library size of selected KP and Tgfbr2 spots in the section, applied log1p and centred within section over the spots in the comparison. The van Elteren statistic weighted the rank sum from each section by the reciprocal of one plus its spot count. For the regression on region totals, we summed raw counts across spots within each region, scaled to 10000 molecules and applied log1p before fitting section effects.')
    write(f'To examine the role of section balance, we repeated the analysis on the {reg("section_rank","splits","n",assignments="balanced")} divisions with exactly one selected KP region in each section. The proportion of significant genes for the test of region means rose from {reg("region_welch",code="p2")}% overall to {reg("region_welch",code="p2",assignments="balanced")}%. With section effects in the regression on region totals, the proportion was {reg("pseudobulk_blocked",code="p2")}% over all {reg("pseudobulk_blocked","estimable","n")} estimable divisions and {reg("pseudobulk_blocked",code="p2",assignments="balanced")}% in the balanced subset. In one division the label was completely determined by section. The regression could not estimate a label effect, and the original rank procedure returned no discoveries under its zero-variance rule.')
    write(f'Preserving the section structure also mattered for the shuffled control. Across five shuffles of spot membership within sections, pooling the ranks across sections still gave {reg("pooled_rank",layout="shuffle")}% significant genes, even after centring. Ranking within sections reduced this to {reg("section_rank",layout="shuffle")}%. We therefore used the stratified test when comparing the observed regions with five sets of matched-size patches on each of the two tissue areas shown in Fig. 6c.')
    write(f'Because the original annotations relied on expression clustering, we examined how much the result depended on the genes that might have contributed to that clustering. The exact feature lists were unavailable. Excluding WPRE and the union of approximate variable-gene lists from both clustering stages left {reg("section_rank","genes","n",family="without_proxy")} genes. Of these, {reg("section_rank",family="without_proxy")}% were significant on average. Exclusion changed the set of genes under test while retaining the original expression-defined regions, so it could only partly address circularity.')

    write('For the stromal contrast, we compared four Tgfbr2 annotations with all thirteen generic KP annotations. The original comparison distinguished ten canonical KP labels from three infiltrated labels [[D6Code]]. Our broader comparison used the deposited annotations without assuming a common control genotype. For each region we summed Col1a1, Col1a2, Col3a1, Dcn and Lum counts, normalized to 10000 molecules and applied log1p. We calculated the mean Tgfbr2 score minus the mean KP score within each informative section. We then averaged these differences within mice and finally across mice. The paired sign-flip test assumes independent differences symmetric about zero under the null.')
    def res(label,col):
        return get('regions/tables/resolution',col,'n',design=label,family='all')
    write(f'A separate gene-wise analysis illustrates the effect of restricting which regions can exchange labels. Using the same absolute stratified rank statistic, we counted assignments at least as extreme as the observed assignment, including the observation itself. Allowing all {res("annotation_all","assignments")} assignments yielded {get("regions/tables/annotation","discoveries","n",family="all",method="unrestricted_exact")} discoveries after BH correction. Keeping the number of Tgfbr2 labels fixed within sections left {res("annotation_conditioned","assignments")} assignments and yielded {get("regions/tables/annotation","discoveries","n",family="all",method="section_rank_exact")} discoveries. This restriction changed both the comparison and the smallest attainable P value.')
    write(f'The number of possible assignments limits the resolution of multiple testing. Even if several genes attained the minimum P value, the ordered P values could first cross the BH threshold at rank {res("annotation_all","first_bh_rank")} under unrestricted assignment and rank {res("annotation_conditioned","first_bh_rank")} under assignment within sections. In the balanced KP exercise the earliest possible rank was {res("kp_balanced","first_bh_rank")}. With so few allocations, a lack of discoveries gives limited evidence about the absence of an effect.')

    sub('S5. Matching baseline error and transferring thresholds')
    write('We matched baseline rejection separately for each method and evaluation patient. We chose the first attainable P value for which the cumulative proportion of baseline tests reached 5%. If the proportions below and at or below this cutoff were a and b, we gave each observation exactly at the cutoff weight (0.05 − a)/(b − a). Smaller P values received weight one and larger values zero. Applying the same weights after adding transcripts gives the expected detection rate under a randomized decision at the boundary.')
    write(f'With few reference draws, many groups can share the smallest attainable P value. With 199 draws under N0, an average of {get("direction/resolution","through",split="test",scope="available",method="N0")}% of baseline groups attained the smallest possible two-sided P value. Matching at 5% therefore required accepting only a fraction of those tied results as significant. With a fresh set of 9999 draws, the proportion at the minimum was still {probe("N0_high","min_mass")}%, and matched detection changed from {perf("N0",20,"matched")}% to {probe("N0_high","matched")}%. The new draws changed both the resolution and the realised reference sample. N0z gave {perf("N0z",20,"matched")}% matched detection under a different model for the tail. These differences caution against ranking the methods by small differences in matched detection.')
    def trained(m,col,code,scope='available'):
        return get('curves',col,code,'P cutoff' if col=='train_cut' else 'weight',
                   donor='B1',method=m,arm='method',feature='panel',scope=scope,effect=0)
    write(f'To transfer thresholds, we pooled the baseline distributions of the training patients with usable groups, giving each patient equal weight. We estimated the cutoff and boundary weight once for each method and applied them to the evaluation patients. Rigid and Reflect both used a cutoff of {trained("Rigid","train_cut","2")} with boundary weights of {trained("Rigid","train_weight","3")} and {trained("Reflect","train_weight","3")}, respectively. Omitting each training patient in turn gave evaluation baseline rates of {get("training_range","low",method="Rigid")}–{get("training_range","high",method="Rigid")}% for Rigid and {get("training_range","low",method="Reflect")}–{get("training_range","high",method="Reflect")}% for Reflect. For Field the range widened to {get("training_range","low",method="Field")}–{get("training_range","high",method="Field")}%. The upper extreme arose when only one testable pair remained in training.')

    write(f'Requiring a result from every method also changed the training sample. We took the intersection of groups available for N0, N0z, Regrow, Oracle, Rigid, its 99-draw variant, Reflect and Field. This left {stat("train_usable")} training pairs. After refitting on this intersection, the Rigid cutoff rose to {trained("Rigid","train_cut","2","common")} and the Reflect cutoff to {trained("Reflect","train_cut","2","common")}. Table S3 therefore reflects changes in both the population used to set the threshold and the population on which we evaluated it.')
    rows=[['Reference','Before','After','Matched','Transfer 0%','Transfer +20%']]
    for m in ['N0','N0z','Regrow','Oracle','Rigid','Reflect','Field']:
        rows.append([m]+[perf(m,e,metric,'common') for e,metric in [(0,'nominal'),(20,'nominal'),(20,'matched'),(0,'transferred'),(20,'transferred')]])
    table('Table S3. Detection on the groups that all methods could test',rows)
    write(f'Percentages average over {flow("total")} evaluation patients with {stat("test_usable")} testable pairs in total. The columns use the conventions of Table 2. Restricting observed groups to those that Field can move also changes the distribution of observed shapes. Oracle continues to sample from the original growth process. Its reference groups may therefore differ systematically from this restricted set.','note')
    rows=[['Method','Mean Δ','Low','High','Donors','Holm P']]
    for m in ['Rigid','Reflect','Field']:
        rows.append([m,dh(m,'mean'),dh(m,'lower'),dh(m,'upper'),dh(m,'donors','n'),dh(m,'holm','5')])
    table('Table S4. Paired changes in baseline rejection relative to unrestricted sampling',rows)
    write('Mean differences and simultaneous 95% limits are percentage points. For each row we compared the indicated method with N0 on the groups both could test. Negative differences indicate less rejection. Holm-adjusted sign tests concern the direction of patient differences. The transfer intervals in the main text are pointwise and condition on the training patients.','note')

    write(f'We checked the sensitivity of the growth controls to reusing reference samples by drawing 999 independent growth references for each of five batches. Rejection averaged {probe("Oracle")}% when we repeated the full growth process and {probe("Regrow")}% when we grew only one group. Additional file 1 gives gene-specific results, changes in significance, analyses holding reference scores fixed after injection and receiver operating characteristic (ROC) curves. The curves in Fig. 5c describe the evaluation sample because the same groups supplied the baseline thresholds and the outcomes after injection.')

    sub('S6. What the published data could validate')
    def agreement(k,col):
        return get('audit/reconciliation',col,'n',metric='coefficient_agreement',stratum=k)
    write(f'The PEtracer comparison required us first to reproduce a published measure of spatial autocorrelation. Using the source cell population, the reconstruction matched the spatial coefficient to two decimals for {agreement("source_spatial_i","numerator")} of {agreement("source_spatial_i","denominator")} genes [[D2S26,D2Code]]. Restricting the population as in the earlier protocol gave {agreement("e5_spatial","numerator")} matches. Restoring the original population resolved the numerical discrepancy. The protocol also required a particular ordering of the coefficients, which failed even on the published values. We therefore retained the original decision to withhold any estimate of changes in published discoveries.')
    write(f'The HER2ST annotations supported two distinct comparisons with invasive carcinoma. The earlier stromal analysis found a mean excess of {get("report","stroma_mean","2","molecules per 10000")} stromal transcripts per 10000 molecules in connective tissue across {stat("stroma_patients")} patients (P = {get("report","stroma_two_sided_p","3","P value")}). For the new immune analysis we pooled counts within each annotated compartment and compared rates per 10000 molecules by paired sign flips. One section lacked MS4A1 and two lacked the immune compartment. Requiring at least ten spots per compartment retained {get("pathology_summary","donors","n",minimum=10)} patients, with a mean immune-marker difference of {get("pathology_summary","mean","2","molecules per 10000",minimum=10)} per 10000 molecules (P = {get("pathology_summary","p","2","P value",minimum=10)}). Neither comparison supplied an independently established lineage effect.')

    sub('S7. Reproducing the analyses and tracing design changes')
    write('The companion repository records the primary design at commit 443a5bd. The integration directory contains the section identifiers, input hashes, random seed specification, analysis code and numerical claim ledger. The ledger identifies each source table, row selector, column and rounding rule. These records allow the reader to distinguish the planned benchmark from the exploratory checks prompted by its results [[Weber,Morris]].')
    write('Two implementation errors required correction. The first batched test used strict inequalities in the tails. We restored inclusive counting, verified the group memberships against the original draws and recomputed the affected results. A preliminary coverage estimate also omitted patients with no complete tests. We restored those patients to the coverage denominator while continuing to calculate rejection only for completed tests. One extreme normal-tail probability fell below floating-point precision. We flagged it in the export and stored the smallest positive floating-point value. All randomization probabilities remained positive.')
    write('After inspecting the main outcomes, we examined the direction of the significant results, the composition of the selected cells, the separate distance requirements and the influence of individual training patients. These exploratory checks helped explain the findings. They left the primary panel, evaluation patients, calibration limits and original study decisions unchanged.')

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
