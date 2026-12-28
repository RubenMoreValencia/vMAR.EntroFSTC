import sys,random,math,pathlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/"bindings/python"))
from entrofstc import trajectory,kl
lib=sys.argv[1];rng=random.Random(17)
for n in range(2,20):
    z=[rng.random() for _ in range(n)]
    p=[v/sum(z) for v in z]
    h=-sum(v*math.log(v) for v in p if v)
    r=trajectory([0,1],[z,z],lib)
    assert abs(r["mean"]-h)<1e-12
    assert abs(kl(z,z,lib))<1e-12
assert math.isinf(kl([1,0],[0,1],lib))
print("EntroFSTC Python oracle PASS")
