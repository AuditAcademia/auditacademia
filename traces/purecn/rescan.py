import collections
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import re

import supplements
from supplements import textparts

supplements.rx = re.compile(
    "power|purecn|powered|plotAbs|RunAbsoluteCN|PowerDetect|filterVcf", re.I
)

rex = re.compile(
    r"power(?:ed)?\W{1,10}(?:\w+\W+){0,6}?(?:somatic|mutati|sub-?clon|coverage|detect|variant|cell fraction|tumou?r purity|allele)|(?:somatic|mutation|sub-?clonal|coverage|detection|variant|allele)\W{1,10}(?:\w+\W+){0,4}power\b|\bcarter.{0,42}power\b|power.{0,42}\bcarter\b|\bpower\b(?=.{1,800}Purity.{1,400}Ploidy)|minimum powered|powerdetectsomatic",
    re.I,
)


def go(p):
    x = json.loads(p.read_bytes())
    if x["status"] not in ("match", "no_match"):
        return []
    out = []
    try:
        f = p.with_suffix(Path(x["file"]).suffix.lower())
        for idx, t in textparts(f.read_bytes(), f.suffix):
            t = " ".join(t.split())
            if p.with_suffix(Path(x["file"]).suffix.lower()).suffix in (
                ".docx",
                ".pptx",
                ".zip",
                ".xlsx",
                ".txt",
                ".csv",
            ):
                for m in re.finditer(
                    r"power(?:[\s_-]?(?:ed|detect|calc|somatic))?|purecn", t, re.I
                ):
                    out.append(
                        [
                            x["id"],
                            x["file"],
                            idx,
                            t[max(0, m.start() - 78) : m.end() + 105],
                        ]
                    )
                    if len(out) > 14:
                        return out
            for m in rex.finditer(t):
                out.append(
                    [
                        x["id"],
                        x["file"],
                        idx,
                        t[max(0, m.start() - 112) : m.end() + 145],
                    ]
                )
                if len(out) > 25:
                    return out
    except Exception as e:
        print(str(e)[:60])
    return out


if __name__ == "__main__":
    with ThreadPoolExecutor(3) as pool:
        r = sum(pool.map(go, list(Path("extra").glob("*.json"))), [])
    Path("third.json").write_text(json.dumps(r))
    print(len(r), collections.Counter(t[0] for t in r))
