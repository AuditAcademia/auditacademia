"""Regenerate project inputs from public MC3. Outputs with case IDs stay local."""
import sys, csv, gzip, collections, pathlib, hashlib
raw, out = map(pathlib.Path, sys.argv[1:3])
assert sys.argv[3:] in ([], ["--pass-only"])
keep = {b'PASS'} if sys.argv[3:] else {b'PASS',b'wga',b'native_wga_mix'}
out.mkdir(exist_ok=True)
def digest(p):
    h = hashlib.md5()
    with open(p,'rb') as fh:
        for buf in iter(lambda: fh.read(2**20), b''):
            h.update(buf)
    return h.hexdigest()
mapping = {}
cases = raw/'gdc_tcga_cases.tsv'
maf = raw/'mc3.v0.2.8.PUBLIC.maf.gz'
for p in (cases, maf):
    print(p.name, digest(p), flush=True)
with cases.open(encoding='utf-8-sig') as f:
    for r in csv.DictReader(f,delimiter='\t'):
        k, v = r['submitter_id'], r['project.project_id']
        if v.startswith('TCGA-'):
            assert mapping.setdefault(k, v) == v
assert len(set(mapping.values())) == 33
files = {p:(out/(p+'.tsv')).open('wb') for p in sorted(set(mapping.values())|{'PANCAN'})}
for f in files.values():
    f.write(b'sampleID\tchr\tpos\tref\talt\n')
seen, samples = set(), collections.defaultdict(set)
flags, kept, missed, dup = collections.Counter(), collections.Counter(), 0, 0
with gzip.open(maf,'rb') as f:
    hdr = next(l for l in f if not l.startswith(b'#')).strip().decode().split('\t')
    barcode, chrom, pos, ref, alt, flt = [hdr.index(k) for k in ('Tumor_Sample_Barcode','Chromosome','Start_Position','Reference_Allele','Tumor_Seq_Allele2','FILTER')]
    last=max(barcode, chrom, pos, ref, alt, flt)+1
    for line in f:
        fields = line.split(b'\t',last)
        tag=fields[flt]
        flags[tag]+=1
        if tag not in keep:
            continue
        case = fields[barcode][:12]
        group = mapping.get(case.decode())
        if not group:
            missed+=1
            continue
        row=b'\t'.join((case, fields[chrom].removeprefix(b'chr'), fields[pos], fields[ref], fields[alt]))+b'\n'
        if row in seen:
            dup+=1
            continue
        seen.add(row)
        samples[group].add(case)
        kept[group]+=1
        files[group].write(row)
        files['PANCAN'].write(row)
for f in files.values():
    f.close()
print('raw, selected before deduplication, unmapped, duplicates',sum(flags.values()),[(k,flags[k]) for k in sorted(keep)],missed,dup)
print('pooled',len(seen),len(set.union(*samples.values())))
for group in sorted(kept):
    print(group,len(samples[group]),kept[group])
