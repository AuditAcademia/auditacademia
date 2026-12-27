"""Make inputs/paper.txt (tags stripped, whitespace collapsed) from the PMC XML. Used only for phrase searches."""
import re
x = open("inputs/paper.xml", encoding="utf-8").read()
t = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", x))
open("inputs/paper.txt", "w", encoding="utf-8").write(t)
print("characters", len(t))
