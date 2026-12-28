"""Create the 2010-2024 climate and incidence file. Standard library only.
Use the published snapshot to reproduce exactly. Source series can be revised.
Run python climate_extract.py [ERA5_OWID.csv] [output.csv] in this directory.
"""
import csv, hashlib, io, sys
from pathlib import Path
from urllib.request import urlopen
url = 'https://ourworldindata.org/grapher/average-monthly-surface-temperature.csv?country=IND~IDN~PHL~ZAF~BRA'
data = Path(sys.argv[1]).read_bytes() if len(sys.argv)>1 else urlopen(url,timeout=90).read()
print('Temperature archive SHA-256', hashlib.sha256(data).hexdigest())
codes = ['IND','IDN','PHL','ZAF','BRA']
temperatures = {}
for r in csv.DictReader(io.StringIO(data.decode('utf-8-sig'))):
    if r['Code'] in codes and '2010-01' <= r['Month'] <= '2024-12':
        key = (r['Code'], r['Month'])
        assert key not in temperatures and -80 < float(r['Monthly average']) < 70
        temperatures[key] = r['Monthly average']
assert len(temperatures)==900
with Path(__file__).with_name('five_countries.csv').open(encoding='utf8') as f:
    tb={int(x['year']):x for x in csv.DictReader(f)}
out=io.StringIO()
w=csv.writer(out,lineterminator='\n')
w.writerow(['country_id','year','incidence_per_100k']+['temp_C_%02d'%i for i in range(1,13)])
for index,code in enumerate(codes,1):
    for y in range(2010,2025):
        w.writerow([index,y,tb[y][code]]+[temperatures[code,'%d-%02d'%(y,m)] for m in range(1,13)])
target=Path(sys.argv[2] if len(sys.argv)>2 else 'new_panel.csv')
target.write_bytes(out.getvalue().encode())
print('Panel SHA-256',hashlib.sha256(target.read_bytes()).hexdigest())
