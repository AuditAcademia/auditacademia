"""Count MAF gene labels before filtering. No inference about coverage."""
import sys,gzip,collections
labels = (b"MUC19", b"TDRD15", b"TTN", b"MUC16")
locations=[]
effects=collections.Counter()
counts = {g:collections.Counter() for g in labels}
with gzip.open(sys.argv[1],"rb") as f:
    fields = next(row for row in f if not row.startswith(b"#")).rstrip().split(b"\t")
    assert fields[0]==b"Hugo_Symbol"
    k = fields.index(b"FILTER")
    for row in f:
        gene = row.split(b"\t",1)[0]
        if gene in counts:
            a = row.split(b"\t",k+1)
            counts[gene][a[k]]+=1
            if gene==b"MUC19" and a[k] in (b"PASS",b"native_wga_mix",b"wga"):
                assert fields[3:7]==[b"NCBI_Build",b"Chromosome",b"Start_Position",b"End_Position"]
                locations.append((a[3],a[4],int(a[5]),int(a[6])))
                effects[a[8]]+=1
for gene,c in counts.items():
    print(gene.decode(),sum(c.values()),sum(c[f] for f in (b"PASS",b"native_wga_mix",b"wga")))
print(collections.Counter(x[:2] for x in locations),min(x[2] for x in locations),max(x[3] for x in locations),effects)
