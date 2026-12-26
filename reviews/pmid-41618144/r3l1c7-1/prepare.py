"""Prepare exact GenVisR expressions for isolated testing. Does not execute R."""
import hashlib, pathlib, sys, tarfile, re

fn = pathlib.Path(sys.argv[1])
dest = pathlib.Path(sys.argv[2])
dest.mkdir(parents=True, exist_ok=True)
assert hashlib.sha256(fn.read_bytes()).hexdigest() == "3542d1c977b45ca31fc7264170e03ac66c0d7d412c6123288ffe84d984802338"
with tarfile.open(fn) as pkg:
    lines=pkg.extractfile("GenVisR/R/deprecated.R").read().decode().splitlines()
def block(i,j):
    return "\n".join(lines[i-1:j])+"\n"
coverage=int(re.search(r"coverageSpace=(\d+)",block(125,125))[1])
mini = pathlib.Path(__file__).with_name("example.csv").read_text().replace("\r\n","\n")
(dest/"example.csv").write_bytes(mini.encode())
for name in ("stock","filtered"):
    src=block(331,368)
    src+="""
x <- waterfall_Custom2anno(read.csv("example.csv",stringsAsFactors=FALSE),NULL)
x$sample <- as.factor(x$sample)
x$gene <- as.factor(x$gene)
x$trv_type <- as.factor(x$trv_type)
"""
    src+=block(999,1001)
    if name=="filtered":
        src+='x <- x[toupper(x$trv_type) %in% c("SILENT", "MISSENSE_MUTATION"), , drop = FALSE]\n'
    src+=block(1002,1007)
    src+='print(mutation_counts)\n'
    src+='x <- as.data.frame(mutation_counts, responseName="mutation_total")\n'
    src+='coverage_space <- '+str(coverage)+'\n'
    src+=block(852,853)
    src+='print(x, row.names=FALSE)\n'
    (dest/(name+".R")).write_bytes(src.encode())
