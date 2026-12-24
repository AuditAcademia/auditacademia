"""Prepare local R files from fixed line ranges. Do not execute them on the host."""
from pathlib import Path
import sys, hashlib, json, re
import openpyxl
here=Path(__file__).resolve().parent
repo,excel,target=map(Path,sys.argv[1:])
def sha(b):
    return hashlib.sha256(b.replace(b"\r\n",b"\n")).hexdigest()
hashes={line[:64]:line[65:].rsplit(" ",1)[0] for line in (here/"published.txt").read_text().splitlines() if re.match("^[0-9a-f]{64} ",line)}
def src(pattern,start,end=None):
    file,=repo.glob(pattern)
    b=file.read_bytes()
    if hashes[sha(b)]!=file.relative_to(repo).as_posix():
        raise ValueError(file)
    return '\n'.join(b.decode('utf-8-sig').splitlines()[start-1:end or start])
if hashlib.sha256(excel.read_bytes()).hexdigest()!="b56bb4a30669ae5f9bb5408d05de06d2a8035263de0de974d3a11dca4dd53bfa":
    raise ValueError("Check the workbook version")
demo=json.loads((here/"examples.json").read_text())
w=openpyxl.load_workbook(excel,data_only=True,read_only=True)
data={}
for i in [11,12,37,38]:
    rows=list(w['Supplementary Table '+str(i)].values)[2:]
    for col in zip(*rows):
        if col[0] in ('SBS88','ID18','ID14','ID2','SBS5','SBS89','ID1','SBS1'):
            data[i,col[0]]=sorted(col[1:])
def vec(x):
    assert all(isinstance(v,(float,int)) for v in x)
    return "c("+",".join(map(str,x))+")"
target.mkdir(exist_ok=False)
for repair in [False,True]:
    mode="aligned" if repair else "published"
    output=['print(R.version.string)',f'cat("Mode {mode}\\n")']
    add=output.append
    add("d_rec_mss=data.frame(i=1:11,"+",".join(k+"="+vec(x) for k,x in demo["hotspots"].items())+")")
    for stem,l in [('5c_',38),('5d_',26),('ST24-',41),('ST47-',41),('ST49-',41),('ST51-',42),('ST53-',42)]:
        rule=src(stem+'*.R',l-1,l)
        if repair:
            rule=rule.replace('colSums(d_rec_mss[,-1])','colSums(d_rec_mss[,-1]>0)').replace(' > threshold_rec_muts',' >= threshold_rec_muts')
        add(rule)
        add(f'cat("{stem}",rec_muts_to_consider,"\\n")')
        expected=['ten','eleven'] if repair else ['eleven','nineWithRepeats']
        add('stopifnot(identical(rec_muts_to_consider,c("'+ '","'.join(expected)+'")))')
    # Age coding and signal comparisons isolated from the tidyverse wrappers.
    add("metadata=data.frame(age_diag=c(39,40,49,50,69,70,71))")
    add(src('0_Create_df.R',48,65))
    add('print(metadata)')
    add(src('3c-e*.R',78))
    chart=src("3c-e*.R",44).split('n_sig = ')[1].split(') %>%')[0]
    high=src("3c-e*.R",99).split("~")[1][:-2]
    small=src("3c-e*.R",95).split(' = ')[1].replace('dfmodel_low_prev[,sigs_low_prev]','.')
    for name,x in list(demo["signals"].items())+[(k,data[j,k]) for j,k in [(11,'SBS88'),(12,'ID18'),(12,'ID14'),(12,'ID2'),(11,'SBS89')]]:
        add(f'.={vec(x)}')
        add('signature_of_interest="version_test"')
        add('.data=list(version_test=.)')
        add('any_count='+chart)
        add('test_count=sum(if (any_count/length(.)>threshold) '+high+' else '+small+')')
        add('bar='+('test_count' if repair else 'any_count'))
        add(f'cat("{name}  n",length(.)," bar",bar," model",test_count,"\\n")')
    # Keep the mean contrast from the note, with its group labels fixed.
    rule=src("Supplementary_Note/Stats_enrichment_clock-like_MSI.R",24,25)
    if repair:
        rule=rule.replace("mean(","median(")
    for key,a,b in [('outlier',*demo['clock'][0]),('balanced',*demo['clock'][1])]+[(k,data[j,k],data[j+26,k]) for j,k in [(12,'ID2'),(11,'SBS5'),(11,'SBS1'),(12,'ID1')]]:
        add(f'met=data.frame(Status=rep(c("MSS","MSI"),c({len(a)},{len(b)})), signal={vec(a+b)})')
        add('signature="signal"')
        add("invisible("+rule+")")
        add(f'cat("{key}  FC",format(FC,digits=10),"\\n")')
    # Fit the formula objects on artificial predictors to inspect model terms, not study estimates.
    add('set.seed(2041)')
    add('d=data.frame(value=rbinom(200,1,.5), age_group=ordered(rep(1:5,40)), sex=rbinom(200,1,.5), tumorsite_group=factor(sample(1:3,200,TRUE)), ancestry=factor(sample(1:4,200,TRUE)), purity=runif(200), matrix(rnorm(1000),200,5))')
    add("names(d)[7:11]=paste0('PC',1:5)")
    for n in (7,8):
        f=15-n if repair else n
        rule=src(f'SF{f}c-e*.R',169 if f==7 else 167).split('(value ~ ')[1].split(',family')[0]
        add('f=glm(value ~ '+rule+', data=d, family=binomial())')
        add(f'cat("SF{n}c terms",attr(terms(f),"term.labels"),"\\n")')
    payload=("\n".join(output)+"\n").encode()
    (target/(mode+".R")).write_bytes(payload)
    print(mode,sha(payload))
