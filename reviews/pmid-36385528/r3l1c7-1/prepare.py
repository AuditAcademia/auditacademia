"""Extract a fixed R expression. Never run it on the host."""

from pathlib import Path
import csv, hashlib, sys
from openpyxl import load_workbook

src, workbook, dest = map(Path, sys.argv[1:])
dest.mkdir(parents=True, exist_ok=True)
b = (src / "patient_samples/DE.r").read_bytes().replace(b"\r\n", b"\n")
assert (
    hashlib.sha256(b).hexdigest()
    == "c5d23a412c1a1343376107ff1d89224b7fa10881168fa0dc48cd5fa377ac2969"
)
assert (
    hashlib.sha256(workbook.read_bytes()).hexdigest()
    == "6037ae8d0477002abdbf07eeadf7bcbf3a670621290c30b1a75fabe7ec66781a"
)
code = b.decode().splitlines()
# Use the archived sort and vector construction. Skip write.csv and all other steps.
part = "\n".join(code[27:29] + code[32:36])
(dest / "examples.csv").write_bytes(
    Path(__file__).with_name("examples.csv").read_bytes()
)
book = load_workbook(workbook, read_only=True, data_only=True)
rows = list(book["Supplementary Table 8"].values)[7:]
book.close()
for i in (0, 1, 2, 3, 4, 5, 6):
    with (dest / ("block%d.csv" % (i + 1))).open("w", newline="") as out:
        w = csv.writer(out)
        w.writerow(["id", "avg_log2FC", "p_val_adj"])
        for j, r in enumerate(rows):
            fc, p = r[i * 7 + 2], r[i * 7 + 5]
            if fc == None and p == None:
                continue
            assert isinstance(fc, (float, int)) and isinstance(p, (float, int))
            w.writerow([j + 1, fc, p])
setup = """for(filename in c("examples.csv",paste0("block",1:7,".csv"))){
    seurat_object.markers=read.csv(filename,row.names=1)
"""
end = """
    cat(filename, length(markers_seurat_object))
    if(filename=="examples.csv") cat(" order",names(markers_seurat_object))
    cat("\\n")
}
"""
align = (
    "    seurat_object.markers <- subset(seurat_object.markers, p_val_adj <= 0.05)\n"
)
for name, pre in [("archived", ""), ("methods", align)]:
    (dest / (name + ".R")).write_text(
        setup + pre + part + end, encoding="utf-8", newline="\n"
    )
