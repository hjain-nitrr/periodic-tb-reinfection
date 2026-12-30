"""Make the five-row sensitivity input from two public CC BY 4.0 data sources.
Houben and Dodd (2016) S1 Results, https://doi.org/10.1371/journal.pmed.1002152.s007
World Bank WDI SP.POP.TOTL (2014), https://data.worldbank.org/indicator/SP.POP.TOTL
Changes: select five countries, remove thousands separators and join populations.
Source license https://creativecommons.org/licenses/by/4.0/
Use two local files as arguments or no arguments to download the current versions.
The World Bank releases revisions. Use the archived CSV to reproduce the paper.
"""
import csv, hashlib, io, re, sys, urllib.request, zipfile
from pathlib import Path
urls = ['https://journals.plos.org/plosmedicine/article/file?type=supplementary&id=10.1371/journal.pmed.1002152.s007',
        'https://api.worldbank.org/v2/en/indicator/SP.POP.TOTL?downloadformat=csv']
files = [Path(f).read_bytes() for f in sys.argv[1:]] if len(sys.argv)>1 else [urllib.request.urlopen(u,timeout=120).read() for u in urls]
country = ['IND','IDN','PHL','ZAF','BRA']
for data in files:
    print(hashlib.sha256(data).hexdigest())
ltbi = {r['iso3']:list(map(int,re.findall(r'\d+',r['All LTBI'].replace(',',''))))
        for r in csv.DictReader(files[0].decode('utf-8-sig').splitlines()[1:]) if r['iso3'] in country}
with zipfile.ZipFile(io.BytesIO(files[1])) as z:
    rows = csv.reader(io.StringIO(z.read(next(n for n in z.namelist() if n.startswith('API_'))).decode('utf-8-sig')))
    header = next(row for row in rows if len(row)>1 and row[1]=='Country Code')
    pop = {row[1]:int(row[header.index('2014')]) for row in rows if len(row)>1 and row[1] in country}
with Path(__file__).with_name('ltbi2014.csv').open('w',newline='',encoding='utf-8') as dest:
    writer = csv.writer(dest,lineterminator='\n')
    writer.writerow(['id','population','mean','lower_quartile','upper_quartile','iso3'])
    for j,c in enumerate(country,1):
        m,l,u = ltbi[c]
        assert 0<l<m<u<pop[c]
        writer.writerow([j,pop[c],m,l,u,c])
