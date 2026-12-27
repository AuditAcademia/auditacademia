"""BRIM-3. Work with published aggregate data only. No network, no participant records."""
import collections
import json
import re
import sys
import xml.etree.ElementTree as et
from math import comb, exp, log, sqrt
from pathlib import Path
from statistics import median
from zipfile import ZipFile

import fitz
from bs4 import BeautifulSoup
from scipy import stats

root = Path(sys.argv[1])
out = {}
first = "article.pdf"
app = "nejmoa1103782_appendix.pdf"
stat = "FDA-202429-statistical.pdf"
final = "PMC5834156.1.pdf"
german = "GBA-2013-09-Vemurafenib.pdf"
nice = "NICE-TA321.pdf"

def text(name, page):
    with fitz.open(root / name) as d:
        return ' '.join(d[page - 1].get_text().split())


def pct(x, n):
    return (200*x+n)//(2*n)  # integer percent, nearest, half up


def counts(den, label):
    return [i for i in range(den+1) if pct(i, den) == label]


def cp(x, n):
    ci = stats.binomtest(x, n).proportion_ci(.95, method="exact")
    return [100 * float(c) for c in ci]


def compare(a, n, b, m):
    # Probability ordering, conditional on margins. Integer weights avoid near ties.
    k = a+b
    ways = [comb(n, i)*comb(m, k-i) for i in range(max(k-m, 0), min(n, k)+1)]
    assert sum(ways) == comb(n+m, k)
    observed = comb(n, a)*comb(m, b)
    p = sum(x for x in ways if x <= observed)/sum(ways)
    assert abs(stats.fisher_exact([[a, n-a], [b, m-b]]).pvalue-p) < 1e-10
    return dict(counts=[a, n, b, m], percent=[100*a/n, 100*b/m],
                gap_points=100*(a/n-b/m), p=p)


def interaction(t1, t2):
    # Approximate, independent, two-sided Wald calculation on printed estimates.
    z = stats.norm.ppf(.975)
    beta = log(t1[0]/t2[0])
    se = sqrt(sum(log(b/a)**2 for _, a, b in [t1, t2]))/(2*z)
    return dict(ratio=exp(beta), interval=[exp(beta-z*se), exp(beta+z*se)],
                se=float(se), p=float(2*stats.norm.sf(abs(beta)/se)))



# Question 1. Table 1 and two nested populations. Vemurafenib first throughout.
table = text(first, 3)
assert "≤Upper limit of the normal range 142 (42) 142 (42) >Upper limit of the normal range 195 (58) 196 (58)" in table
assert "LDH Elevated 142 (42.1) 142 (42.0) LDH Normal 195 (57.9) 196 (58.0)" in text(stat, 25)
assert "LDH erhöht 142 (42%) 142 (42%) LDH Normal 195 (58%) 196 (58%)" in text(german, 60)
normal, high = [195, 196], [142, 142]
N = [337, 338]
assert [a+b for a, b in zip(normal, high)] == N
nested = []
with fitz.open(root / first) as d:
    for page in (5, 6):
        w = d[page-1].get_text("words")
        nums = []
        for word in ("Normal", "Elevated"):
            (x, y), = [(t[0], t[1]) for t in w if t[4] == word]
            v, = [int(t[4]) for t in w if abs(t[1]-y) < 1 and 105 < t[0]-x < 132 and t[4].isdigit()]
            nums.append(v)
        nested.append(nums)
    drawings = d[6].get_drawings()
assert nested == [[390, 282], [318, 231]]
out["LDH"] = dict(figure_1B_2B_normal_high=nested, printed_normal=[142, 142],
                  corrected_normal=normal, corrected_high=high,
                  total_normal_bounds_from_OS=[390, 390+675-672],
                  high_percent_before_after=[100*x/675 for x in (391, 284)])
assert "17 Jahren" in text(german, 60) and "Central Ethics Committee" in text(german, 60)

# Two indirect comparisons. Fixed characteristics of enrollees, no adjustment to outcomes.
uk = "ta269-switch.pdf"
assert "Elevated LDH 58% NR 44% 34% 36%" in text(uk, 18)
assert "110 (43.7) Unknown 0 2" in text("robert2011.pdf", 5)
assert "34%; BRIM-3 = 58%" in text(nice, 8)
assert "67 (36) 19 (30) 142 (42) 142 (42)" in text("IQWIG-A14-10.pdf", 11)
def gaps(n, before, after, x, den):
    return [100*(a/n-x/den) for a in (before, after)]

out["elevated_LDH_point_gaps_before_after"] = dict(
    BRIM_minus_BREAK=gaps(675, 391, 284, 86, 250),
    same_control_only=gaps(338, 196, 142, 19, 63),
    alt_BREAK_FDA_all=gaps(675, 391, 284, 83, 250),
    alt_BREAK_FDA_known=gaps(675, 391, 284, 83, 239),
    BRIM_control_minus_Robert_control=gaps(338, 196, 142, 110, 252),
    Robert_known_only=gaps(338, 196, 142, 110, 250),
    allow_both_unknowns_high=gaps(338, 196, 142, 112, 252))

# Table 1 on PDF p.12 of the 3 September 2012 appraisal response.
assert "ECOG PS 0 68.68% 67.95% ECOG PS 1 31.32% 32.05%" in text(uk, 12)
assert "Elevated LDH 42.14% 34.94%" in text(uk, 12)
def allowed(n, value):
    return [x for x in range(n+1) if (20000*x+n)//(2*n) == value]

out["ECOG_PS0_columns"] = {
    str(d): {str(v): allowed(d, v) for v in [6868, 6795]} for d in [337, 83]}
assert not allowed(337, 6868) and not allowed(83, 6795)
assert allowed(337, 6795) == [229] and allowed(83, 6867) == [57] and allowed(83, 6868) == []
# 57/83 is 68.6747%, so simply swapping the columns would not repair both.
out["ECOG_PS0_columns"]["nearby_percent"] = [100*229/337, 100*57/83]

# Earlier sequencing was incomplete. Check both possible readings against the follow-up.
def clean(n):
    return " ".join("".join(n.itertext()).split())

extended = et.parse(root / "PMC4382632.1.xml")
body = clean(extended.find(".//body"))
assert "329 for dacarbazine, 328 for vemurafenib" in body and "295 were randomly assigned to vemurafenib and 303 to dacarbazine" in body
assert "LDH >ULN142 (42%)142 (42%)" in clean(extended.find(".//table-wrap"))
assert "295 (88%) 303 (90%)" in text(german, 60)
assert "83 (25%) of 338" in body and "83 Patienten" in text(german, 73)
assert "34% of patients assigned to receive dacarbazine" in text(nice, 8)
assert "34% had switched to any BRAF" in text("latimer2016.pdf", 39)
out["switch"] = dict(Feb2012=100*83/338, final=100*84/338,
                     counts_if_34_of_338=counts(338, 34))
assert [328-33, 329-24-2] == [295, 303] and 673-14-2 == 657
out["allele"] = dict(
    initial_Sanger_table10_OS_interaction=interaction([.58, .33, 1.02], [.44, .17, 1.15]),
    sequenced=673, unresolved=14, wild_type=2, typed_mutations=657,
    printed_E_parenthesis=[328, 329], K=[33, 24], D=[0, 2], E=[295, 303],
    early_K_exact_interval=cp(4, 10), later_K=compare(15, 33, 1, 24),
    later_E=compare(173, 295, 34, 303),
    posthoc_K_vs_E_OS=interaction([.43, .21, .90], [.75, .60, .93]),
    posthoc_K_vs_E_PFS=interaction([.30, .16, .56], [.39, .33, .47]))

# The four analysis populations and event summaries.
assert 413+50+36+7+7+6 == 519 and 519+913+675 == 2107
assert "913 screen failure" in text(app, 7)
assert "Number of PFS Events 106 198" in text(stat, 31)
assert "Number of Events 104 182" in text(stat, 28)
assert "Number of Deaths 43 75" in text(stat, 31)
resp = compare(106, 219, 12, 220)
corrected_chi = 438*(106*220-12*219-219/2)**2/(219*220*118*321)
resp.update(Schouten=float(stats.chi2.sf(corrected_chi, 1)), exact_CIs=[cp(106, 219), cp(12, 220)])
out["trial"] = dict(
    negative_screen_fraction_bounds=[413/1432, (413+913)/1432],
    randomized=N, OS=[336, 336], PFS=[275, 274], response=[219, 220], safety=[336, 282],
    actual_control_nonstart=338-289-1, actual_V_nonstart=337-335,
    untreated=compare(2, 337, 48, 338), untreated_before_the_14_week_cut=[29, 220],
    deaths=[43, 75], additional_PFS_events=[106-104, 198-182],
    Pocock_nominal_alpha=[.045*log(1+(exp(1)-1)*x/196) for x in [98, 118]],
    death_hazard_reduction=1-.37, death_risk_reduction_6m_rounded=1-(1-.84)/(1-.64),
    absolute_survival_difference_6m=.84-.64, response_check=resp,
    if_all_unplotted_controls_responded=compare(106, 219, 12+220-158, 220),
    hazard_ratio_by_cut_no_censor_at_switch=[.37, .47, .76, .81])
out["Figure3"] = []
for zero, caption in [(173.07, 209), (344.28, 158)]:
    bars = sorted((b["rect"].x0, b["rect"].y1) for b in drawings
                  if b["fill"] and 1.22 < b["rect"].width < 1.28
                  and min(abs(b["rect"].y0-zero), abs(b["rect"].y1-zero)) < .1)
    pitches = [v[0]-u[0] for u, v in zip(bars, bars[1:])]
    step = median(pitches)
    assert all(abs(x/step-round(x/step)) < .1 for x in pitches)
    out["Figure3"].append(dict(caption=caption, nonzero=len(bars), shrink=sum(y>zero+.1 for x,y in bars),
                               missing_slots_inside=sum(round(x/step)-1 for x in pitches)))
assert [r["nonzero"] for r in out["Figure3"]] == [203, 152]

# Independent line parser for all 50 pages. Rows contain six count/percent
# fields or dashes. Identify wrapped preferred terms by their first line.
def pmda():
    totals = {}
    rows = {336: {}, 282: {}}
    cell = r"(?:\d+ *\( *\d+\.\d+\)|-)"
    with fitz.open(root / "PMDA-K102_2.pdf") as f:
        for page in range(285, 335):
            s = f[page-1].get_text()
            assert all(k in s for k in ("ae17_sp_07", "NO25026", "MedDRA version 13.1",
                                          "most severe intensity", f"({page-284} of 50)"))
            n = int(re.search(r"N = (\d+)", s)[1])
            assert n == (282 if page < 304 else 336)
            if "ALL BODY SYSTEMS" in s:
                totals[n] = list(map(int, re.search(r"Total Number of AEs +([\d ]+)", s)[1].split()))
            for line in s.split(" CTC Grading")[1].split("Investigator text")[0].splitlines():
                if not re.search(r"\( *\d+\.\d+\)", line):
                    continue
                t = re.fullmatch(r" *(.+?) +(" + cell + r"(?: +" + cell + r"){5}) *", line)
                assert t, (page, line)
                term = t[1].strip()
                if term.lower().startswith("total pts"):
                    continue
                assert term not in rows[n]
                v = [0 if c == "-" else int(c.split("(")[0]) for c in re.findall(cell, t[2])]
                assert v[0] >= sum(v[1:]) and len(v) == 6
                rows[n][term] = (v, page)
    assert totals == {336: [3469,2166,879,288,14,6], 282: [1274,810,303,108,27,9]}
    for n in rows:
        assert [sum(col) for col in zip(*(r[0] for r in rows[n].values()))] == totals[n]
    return rows, totals


jp, totals = pmda()
counts_by_term = lambda n, t: jp[n].get(t, ([0]*6, None))[0]
all_terms = set(jp[336]) | set(jp[282])
any_grade = {s for s in all_terms if any(20*counts_by_term(n,s)[0] >= n for n in jp)}
rounded_over = {s for s in all_terms if any(pct(counts_by_term(n,s)[0],n) > 5 for n in jp)}
on_list = {s for s in all_terms if any(20*sum(counts_by_term(n,s)[2:]) > n for n in jp)}
uncertain = {s for s in all_terms if any(20*(counts_by_term(n,s)[0]-counts_by_term(n,s)[1]) > n
                                         for n in jp)} - on_list
assert uncertain == {"皮膚乳頭腫", "食欲減退"}

# Manual crosswalk in the same order as Table A. Compare every arm count
# directly with both published copies. Keep separate terms even if totals tie.
jp42 = """関節痛 発疹 脱毛症 疲労 悪心 光線過敏性反応 下痢 そう痒症 頭痛 過角化 皮膚乳頭腫 発熱 皮膚乾燥 食欲減退 嘔吐
末梢性浮腫 四肢痛 味覚異常 皮膚有棘細胞癌 筋肉痛 紅斑 便秘 サンバーン 斑状丘疹状皮疹 無力症 ケラトアカントーマ
血中アルカリホスファターゼ増加 脂漏性角化症 咳嗽 上腹部痛 疼痛 手掌・足底発赤知覚不全症候群 日光性角化症 筋骨格痛
皮膚病変 背部痛 浮動性めまい 体重減少 呼吸困難 不眠症 腹痛 好中球減少症""".split()
extra = {"貧血":"Anaemia", "毛孔性角化症":"Keratosis pilaris", "悪寒":"Chills",
         "鼻咽頭炎":"Nasopharyngitis", "アラニン・アミノトランスフェラ":"Alanine aminotransferase increased"}
assert len(jp42) == len(rounded_over) == 42 and set(jp42) == rounded_over
assert len(any_grade) == 47 and any_grade - rounded_over == set(extra)
for name in (app, "NIHMS431913-supplement-suppl.pdf"):
    raw = " ".join(text(name, i) for i in (4,5,6)).split("Arthralgia",1)[1].split("*Adverse")[0]
    pairs = re.findall(r"(\d+) \(<?\d+\) (\d+)(?: \(<?\d+\))?", raw)
    assert len(pairs) == 42
    for term, pair in zip(jp42, pairs):
        assert list(map(int, pair)) == [counts_by_term(n, term)[0] for n in (336,282)]
out["supplement_A"] = dict(raw_cutoff=47, displayed_above_five=42, matched_arm_counts=84,
    PMDA_rows={n:len(jp[n]) for n in jp}, sum_by_term=totals,
    intensity_unknown={n:v[0]-sum(v[1:]) for n,v in totals.items()},
    additional_terms={title:{n:jp[n].get(k) for n in jp} for k,title in extra.items()})

# Journal Table 2. Undo the linked filing's three known grade differences.
j2 = ["Arthralgia", "Rash", "Fatigue", "Cutaneous squamous-cell carcinoma", "Keratoacanthoma",
      "Nausea", "Alopecia", "Pruritus", "Hyperkeratosis", "Diarrhea", "Headache", "Vomiting", "Neutropenia"]
keys = [jp42[i-1] for i in (1,2,4,19,26,5,3,8,10,7,9,15,42)]
printed = text(first, 8).split("Table 2. Adverse Events in 618 Patients.*")[1].split("* Listed")[0]
assert "Photosensitivity" not in printed and on_list-set(keys) == {"光線過敏性反応"}
assert len(on_list) == 14 and set(keys) < on_list
matches = {}
for i,(term,title) in enumerate(zip(keys, j2)):
    group = printed.split(title)[1]
    if i < len(j2)-1:
        group = group.split(j2[i+1])[0]
    grades = {int(g):[int(a),int(b)] for g,a,b in re.findall(
        r"Grade ([2-5]) (\d+)(?: \(<?\d+\))?¶? (\d+)(?: \(<?\d+\))?", group)}
    for arm,n in enumerate((336,282)):
        v = list(counts_by_term(n,term))
        if n == 336:
            if title.startswith("Cutaneous"):
                v[3] += v[1]+v[2]
                v[2] = 0
            elif title == "Keratoacanthoma":
                v[2] += v[1]
            elif title == "Alopecia":
                v[2] += v[3]
                v[3] = 0
        assert [grades.get(g,[0,0])[arm] for g in range(2,6)] == v[2:], title
    matches[title] = grades
photo = [jp[n]["光線過敏性反応"] for n in (336,282)]
assert photo[0][0] == [101,61,30,9,0,0] and photo[1][0] == [10,10,0,0,0,0]
sun = jp[336]["サンバーン"]
assert sun[0] == [31,21,10,0,0,0]
out["table2"] = dict(matches_by_grade=matches, grade_pairs=sum(map(len, matches.values())),
    photosensitivity_total_grades1to5_and_page=photo, sunburn=sun,
    possible_if_missing_were_severe=["Skin papilloma","Decreased appetite"],
    grade_2_or_3=compare(39,336,0,282), percent_if_ungraded_also_severe=100*40/336,
    grouped_repeats_if_124_people=101+31-124, percent_31=100*31/336)

# 2017 update. Read the actual Word rows, keeping structural headings separate.
def docx(k):
    file, = root.glob(f"mdx339*s{k}.docx")
    with ZipFile(file) as z:
        doc = et.fromstring(z.read("word/document.xml"))
    tab, = doc.findall(".//{*}tbl")
    return [[clean(c) for c in row.findall("{*}tc")] for row in tab.findall("{*}tr")]


def cells(row):
    return [int(re.match(r"\d+", t)[0]) if t not in ("", "-") else 0 for t in row[1:]]


def columns(q):
    return list(map(sum, zip(*q)))


def events(k, n):
    rows = docx(k)
    grand = cells(rows[4])
    block, subtotals, terms, unexpected, differences = [], [], [], [], []
    for pos, row in enumerate(rows[5:], 6):
        if not row[1]:
            assert not block
            group = row[0]
            continue
        if row[0].lower().startswith("total patients"):
            continue
        v = cells(row)
        if row[0].lower().startswith("total number"):
            if v != columns(block):
                differences.append([group, v, columns(block)])
            subtotals.append(v)
            block = []
            continue
        terms.append(v)
        block.append(v)
        for grade, (value, t) in enumerate(zip(v, row[1:])):
            percent = "<1" if 100*value < n else str(pct(value,n))
            if value and t.replace(" ", "") != f"{value}({percent})":
                unexpected.append([pos, row[0], grade, t, percent])
    assert not block and columns(subtotals) == grand
    return dict(terms=len(terms), printed=grand, added=columns(terms),
                groups= differences, rounding=unexpected,
                missing_intensity=sum(v[0]-sum(v[1:]) for v in terms))


out["S2"] = events(2, 287)
out["S3"] = events(3, 336)
assert [out[k]["terms"] for k in ("S2","S3")] == [361, 883]
assert len(out["S2"]["groups"]) == 2 and not out["S3"]["groups"]
reg = json.loads((root/"NCT01006980.json").read_text("utf-8-sig"))["resultsSection"]
events_registry = reg["adverseEventsModule"]
groups = events_registry["eventGroups"]
sae = [[g["seriousNumAffected"], g["seriousNumAtRisk"]] for g in groups]
assert sae == [[165,336],[52,293],[44,84]]
out["safety_populations"] = dict(initial_drug_control_and_crossover=sae,
    article_control_and_S2=[52,287], rounded_control=[pct(52,d) for d in (287,293)],
    initial_and_subsequent_exposure_sum=336+84, pct_64_of_337=100*64/337)

# All 42 risk totals. PDF dimensions in points for the supplied edition.
with fitz.open(root / final) as d:
    w = d[4].get_text("words")
def sequence(x1,x2,y):
    row = sorted((t[0], int(t[4])) for t in w
                 if t[4].isdigit() and x1 <= t[0] <= x2 and abs(t[1]-y) < 2.2)
    assert len(row) == 21
    return [n for _,n in row]


panels = [[sequence(170,515,y) for y in (231.4,266.1,275.7)]]
for positions in [(469,493.1,499.4), (635.6,659.9,666)]:
    for x1,x2 in ((83,304),(329,552)):
        panels.append([sequence(x1,x2,y) for y in positions])
ticks = list(range(0,61,3))
assert all(p[0] == ticks[:9]+[37]+ticks[10:] for p in panels)
inconsistent, rises = [], []
for j,arm in enumerate(("V","D"),1):
    overall = panels[0][j]
    for i,(x,y,z) in enumerate(zip(overall, columns([panels[1][j],panels[2][j]]),
                                 columns([panels[3][j],panels[4][j]]))):
        if x != y or x != z:
            inconsistent.append([arm,ticks[i],x,y,z])
        if i and x > overall[i-1]:
            rises.append([arm,ticks[i],overall[i-1],x])
assert rises == [["V",9,281,323]] and inconsistent[0] == ["V",9,323,232,232]
s1 = docx(1)
assert s1[10][0].startswith("Normal")
norm, raised = [cells(r) for r in s1[10:12]]
assert columns([norm,raised]) == [337,338,36,63,53,40,28]
for month, index in [(0,0), (36,3), (48,5)]:
    paper = [v[index:index+2] for v in (norm,raised)]
    plot = [[p[j][month//3] for j in (1,2)] for p in panels[3:]]
    assert plot == (paper[::-1] if month == 0 else paper)


def mix(group):
    return [(x*lo+(n-x)*hi)/n for x,n,lo,hi in zip(group,N,[65.8,61.4],[41.6,24.5])]


out["final_survival"] = dict(
    matches=42-len(inconsistent), mismatch_arm_month_total_ECOG_LDH=inconsistent, rises=rises,
    ticks=panels[0][0], normal_LDH_in_S1=norm, corrected_baseline=normal,
    normal_in_36_without_recorded_progression=100*21/36, deaths_in_36=7,
    one_year_percent=dict(Fig2=[55.7,46.0], weighted_printed=mix(high), weighted_corrected=mix(normal)),
    exploratory_OS_high_vs_normal=interaction([.66,.52,.85], [.88,.70,1.11]),
    exploratory_OS_ECOG1_vs_0=interaction([.68,.52,.91], [.86,.70,1.07]))


def html(fn):
    doc = BeautifulSoup((root/fn).read_bytes(),"html.parser")
    return " ".join(doc.get_text(" ").split())


eu = html("2009-012293-12-results.html")
by_country = {k:int(v) for k,v in re.findall(r"Number of subjects enrolled ([^:]+?): (\d+)",eu)}
assert len(by_country) == 12 and sum(by_country.values()) == 675
assert "Independent data monitoring committee (IDMC) involvement? No" in eu
for iso in ["DE","FR","GB","IT","NL","SE"]:
    assert "E.8.7 Trial has a data monitoring committee Yes" in html(f"EudraCT-protocol-{iso}.html")
assert "independent data and safety monitoring" in text(first,3)
sites = docx(4)[1:]
totals_s4 = collections.Counter()
ambiguity, positive = [], 0
for row in sites:
    country = {"UK":"United Kingdom","USA":"United States"}.get(row[1],row[1])
    if not row[3].isdigit():
        ambiguity.append([country,row[3]])
    size = int(row[3].split("/")[0])
    totals_s4[country] += size
    positive += (size > 0)
assert ambiguity == [["Germany","3/0"]] and set(by_country) == set(totals_s4)
assert by_country.items() - totals_s4.items() == {("United States",139)}
out["S4"] = dict(centers=len(sites), positive=positive, ambiguous=ambiguity,
                 by_country_EU_then_S4={k:[v,totals_s4[k]] for k,v in by_country.items()},
                 total_if_3=sum(totals_s4.values()), total_if_zero=sum(totals_s4.values())-3)

# A related dermatology paper, December cutoff. Check the direction of conditioning.
derm = html("Lacouture-PMC.html")
assert all(s in derm for s in ("29 of the 336","179 patients did not","29 of 124; 23%",
                               "33 of 212; 16%", "December 30, 2010","12 of 29"))
assert 124-29 == 95 and 212-179 == 33
rr = 29/124/(33/212)
se = sqrt(1/29 - 1/124 + 1/33 - 1/212)
# Image Table 4, group the rows by repeated identifier without recording IDs.
# Count one additional singleton based on the accompanying text.
by_case = [(1,0)]*6 + [(1,1)]*4 + [(2,0),(2,1),(3,0),(3,1),(4,2),(5,4)]
assert sum(a for a,b in by_case) == 29 and sum(b for a,b in by_case) == 12
out["dermatology"] = dict(carcinoma_by_photosensitivity=compare(29,124,33,212),
    photosensitivity_by_carcinoma=compare(29,62,95,274), crude_RR=rr,
    crude_RR_95=[rr*exp(z*se) for z in (-1.96,1.96)], HRAS_lesions=[12,29],
    case_summary=[sum(b>0 for a,b in by_case),len(by_case)], fractions=by_case,
    equal_case_weight=sum(b/a for a,b in by_case)/len(by_case), drop_largest=8/24)

print(json.dumps(out, sort_keys=True, indent=2, allow_nan=False))
