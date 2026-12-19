"""Build a dedicated probe folder without running any downloaded program."""

import hashlib
import sys
from pathlib import Path
from zipfile import ZipFile

source = Path(sys.argv[1])
folder = Path(sys.argv[2])
assert (
    hashlib.sha256(source.read_bytes()).hexdigest()
    == "a004df98fae3d83de04f42ecec19f5f1c85b026b3cbd8de6be5cfd3b1241a1e7"
)
with ZipFile(source) as z:
    raw = z.read("code/source/evaluateStability.m")
assert (
    hashlib.sha256(raw).hexdigest()
    == "8c5b4f00484f4abba1990be32c96efb1233565a656e32ac30aa88e83620ef0bb"
)
folder.mkdir()
s = raw.decode("latin1")
anchor = "          centroidsFinal = centroids;"
assert s.count(anchor) == 1
for variant in ["original", "fixed", "log"]:
    target = folder / variant
    target.mkdir()
    data = raw
    if variant == "fixed":
        data = s.replace(
            anchor,
            "          minClusterDist = mean(clusterCompactness(:));\r\n" + anchor,
        ).encode("latin1")
    if variant == "log":
        initial = "      if ( minClusterDist > mean(clusterCompactness(:)) )"
        assert s.count(initial) == 1
        data = s.replace(
            initial,
            "      fprintf(' %.12f',mean(clusterCompactness(:)));\r\n" + initial,
        ).encode("latin1")
    (target / "evaluateStability.m").write_bytes(data)
(folder / "case.csv").write_bytes((Path(__file__).parent / "case.csv").read_bytes())
driver = r"""
warning('off','Octave:shadowed-function');
warning('off','Octave:gnuplot-graphics');
set(0,'defaultfigurevisible','off');
pkg load statistics
args=argv();
v=args{1};
addpath(fullfile(pwd,v));
disp(version());
disp(which('evaluateStability'));
disp(which('pdist'));
disp(which('silhouette'));
d=dlmread('case.csv',',',1,0);
W=d(:,1:3)'/100;
H=d(:,4);
for seed=1:10
  rng(seed,'twister');
  fprintf('seed %d',seed);
  [P,~,E,~,ix,~,~,sil,cc]=evaluateStability(W,H,2,100,'cosine');
  fprintf(' selected %.12f mean_sil %.12f contributions %.1f %.1f labels ',mean(cc(:)),mean(sil),sort(E));
  fprintf('%d',ix);
  fprintf('\n');
  close all;
end
"""
(folder / "runprobe.m").write_text(driver, encoding="ascii", newline="\n")

if len(sys.argv) > 3:
    for tag in ("euclid", "kl"):
        data = (Path(sys.argv[3]) / (tag + ".csv")).read_text("ascii")
        assert len(data.splitlines()) == 40
        assert all(len(row.split(",")) == 110 for row in data.splitlines())
        for row in data.splitlines():
            assert all(float(s) >= 0 for s in row.split(","))
        (folder / (tag + ".csv")).write_text(data, encoding="ascii", newline="\n")
    extra = (
        driver.split("d=dlmread")[0]
        + r"""
for kind={'euclid','kl'}
  tag=kind{1};
  d=dlmread([tag '.csv'],',');
  W=d(:,1:89)';
  H=d(:,90:110);
  for seed=1:10
    rng(seed,'twister');
    fprintf('%s seed %d',tag,seed);
    [P,~,E,~,ix,~,~,sil,cc]=evaluateStability(W,H,4,100,'cosine');
    fprintf(' selected %.12f mean_sil %.12f labels ',mean(cc(:)),mean(sil));
    fprintf('%d',ix);
    fprintf('\n');
    close all;
  end
end
"""
    )
    (folder / "repeat.m").write_text(extra, encoding="ascii", newline="\n")
