"""Read the pinned repository as text. No imports from, or evaluation of, its code."""
from pathlib import Path
import statistics as st
import re, sys, json, hashlib
root=Path(sys.argv[1])
mode=sys.argv[2]
assert mode in ["published","aligned"]
repair=mode=="aligned"
demo=json.loads(Path(__file__).with_name("examples.json").read_text(encoding="utf-8"))
def source(pattern):
    hits=list(root.glob(pattern))
    assert len(hits)==1,pattern
    return hits[0].read_text(encoding="utf-8-sig").splitlines()
def at(pattern,line,needle):
    assert needle in source(pattern)[line-1], (pattern,line)
print("Test",mode)
files=sorted([p for p in root.rglob("*") if p.suffix in [".R",".py"] and ".git" not in p.parts])
print("Scripts scanned",len(files))
assert len(files)==54
for p in files:
    b=p.read_bytes().replace(b"\r\n",b"\n")
    print(hashlib.sha256(b).hexdigest(),p.relative_to(root).as_posix(),len(b.splitlines()))
print("Ancestry term read from fitting expressions, by panel")
for n,wanted in [(7,"5 PCs"),(8,"group")]:
    for panel in ["a","b","c-e"]:
        selected=15-n if repair and panel=="c-e" else n
        pat=f"SF{selected}{panel}_*.R"
        models=[]
        for i,line in enumerate(source(pat),1):
            if not line.lstrip().startswith("#") and "~" in line and ("lm(" in line or ")(value ~" in line):
                rhs=line.split("~")[1]
                has_pcs=all(re.search(r"\bPC%d\b"%k,rhs) for k in range(1,6))
                has_label=bool(re.search(r"\bancestry\b",rhs))
                assert has_pcs!=has_label
                models.append((i,"5 PCs" if has_pcs else "group"))
        assert models and len({m[1] for m in models})==1
        print(n,panel,pat,models,"matches caption",models[0][1]==wanted)
        assert (models[0][1]==wanted)==(repair or panel!="c-e")
print("Hotspot boundary. Reference counts carriers with nonzero calls.")
hits=[]
for p in files:
    raw=p.read_text(encoding="utf-8-sig")
    if "rec_muts_to_consider = names(colSums" not in raw:continue
    lines=raw.splitlines()
    k=next(i for i,line in enumerate(lines) if line.startswith("rec_muts_to_consider = names(colSums"))
    cutoff=int(re.fullmatch(r"threshold_rec_muts\s*=\s*(\d+)\s*",lines[k-1]).group(1))
    assert cutoff==10 and " > threshold_rec_muts" in lines[k]
    hits.append((p.name,k+1))
print(hits)
assert len(hits)==7
for name,vector in demo["hotspots"].items():
    print(name, sum(x>0 for x in vector)>=cutoff if repair else sum(vector)>cutoff)
print("Age figure. Compare count positive in the chart and in the model.")
at("3c-e*.R",44,">0")
at("3c-e*.R",78,"0.7")
at("3c-e*.R",99,"> median(")
at("3c-e*.R",305,"pull(p_val)")
at("3c-e*.R",346,"q_values_age_group")
for key,x in demo["signals"].items():
    seen=sum(v>0 for v in x)
    threshold=st.median(x) if seen/len(x)>.7 else 0
    model=sum(v>threshold for v in x)
    print(key,"bar",model if repair else seen,"model",model)
print("Clock-like ratios. Supplement p. 6 uses medians.")
at("Supplementary_Note/Stats*.R",24,"mean(")
at("Supplementary_Note/Stats*.R",25,"mean(")
for a,b in demo["clock"]:
    fun=st.median if repair else st.mean
    print("ratio",fun(b)/fun(a))
at("0_Create_df.R",62,">69")
at("0_Create_df.R",184,"SBS88_c>0 | metadata$ID18_c>0")
at("5e-f*.R",124,"which.max(value)")
at("5e-f*.R",223,"which.max(value)")
at("4b-d*.R",14,"CRC_MSS_PKS_ECOLI_METADATA.txt")
at("4b-d*.R",19,"pks_status")
print("pks status is read as input. No derivation of the detection threshold in this plotting script.")
print("Age comparison includes 70. SBS88 or ID18 uses presence. Figure 5 takes the largest score.")
