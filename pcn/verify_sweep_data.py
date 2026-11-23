import csv, math, re
from collections import defaultdict
from pathlib import Path
from statistics import mean, stdev

r = Path(__file__).resolve().parent
with (r/'reproducibility/data/datos_experimentales_80.csv').open() as f:
    ref = {(float(x['U']),float(x['a']),int(x['N'])):x for x in csv.DictReader(f)}
group = defaultdict(dict)
files = list((r/'data/sweeps').glob('*/*/Resumen_todos_q.csv'))
for fp in files:
    n, u = fp.parent.parent.name[1:].split('_')
    p = int(re.search(r'_p0([2468])_q$',fp.parent.name)[1])/10
    n,u=int(n),int(u)/10
    with fp.open(encoding='utf-8-sig') as f:
        rows=list(csv.DictReader(f))
    grid={(float(x['a']),float(x['q'])) for x in rows}
    assert len(rows)==110 and grid=={(i/10,j/10) for i in range(10) for j in range(11)},fp
    for x in rows:
        k=(u,float(x['a']),n)
        pk=(p,float(x['q']))
        assert pk not in group[k]
        group[k][pk]=float(x['Cmax']),float(x['alpha'])
full={k:v for k,v in group.items() if len(v)==44}
print(f'{len(files)} files; {len(files)*110} input rows; {len(full)}/80 comparison cells complete')
assert len(files)==32 and set(full)==set(ref)
for i, f in enumerate(['Cmax_exp','alpha_exp']):
    for key, group in full.items():
        values=[x[i] for x in group.values()]
        for fn, col in [(mean,f),(stdev,'DE_'+f)]:
            result, expected = fn(values), float(ref[key][col])
            assert math.isclose(result, expected, rel_tol=1e-10, abs_tol=1e-16 if i else 1e-10), (key,col,result,expected)
print('All 80 means and sample standard deviations match for both statistics.')
