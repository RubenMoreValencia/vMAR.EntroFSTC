"""Synthetic distribution experiment. Set ENTROFSTC_LIBRARY first."""
import os,sys,json,math
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"bindings/python"))
from entrofstc import trajectory
t=[i/10 for i in range(101)]
rows=[[1+v,1] for v in t]
h=[-sum((z/sum(row))*math.log(z/sum(row)) for z in row)/math.log(2) for row in rows]
r=trajectory(t,rows)
data={"title":"Distribución de dos compartimentos","time":t,
      "series":{"Shannon normalizada":h},
      "metadata":{"source":"synthetic","report":r}}
Path(sys.argv[1] if len(sys.argv)>1 else "informe.json").write_text(json.dumps(data,allow_nan=False,indent=2))
