"""Extract annual WHO TB estimates from the World Bank WDI bulk CSV archive.
Usage: python extract.py [path-to-downloaded.zip] [output.csv]
The default output is a new comparison file, leaving the paper snapshot intact.
"""
import csv
import hashlib
import io
from pathlib import Path
import sys
import urllib.request
import zipfile

URL = "https://api.worldbank.org/v2/en/indicator/SH.TBS.INCD?downloadformat=csv"
codes = ["IND", "IDN", "PHL", "ZAF", "BRA"]
data = (Path(sys.argv[1]).read_bytes() if len(sys.argv) > 1
        else urllib.request.urlopen(URL, timeout=90).read())
print("Input SHA-256", hashlib.sha256(data).hexdigest())
with zipfile.ZipFile(io.BytesIO(data)) as z:
    source, = [n for n in z.namelist() if n.startswith("API_") and n.endswith(".csv")]
    rows = list(csv.reader(io.StringIO(z.read(source).decode("utf-8-sig"))))
header, = [r for r in rows if len(r) > 1 and r[1] == "Country Code"]
countries = {r[1]: r for r in rows if len(r) > 3 and r[3] == "SH.TBS.INCD" and r[1] in codes}
out = io.StringIO()
writer = csv.writer(out, lineterminator="\n")
writer.writerow(["year", *codes])
for year in range(2000, 2025):
    cells = [countries[c][header.index(str(year))] for c in codes]
    if not all(float(x) >= 0 for x in cells):
        raise ValueError(year)
    writer.writerow([year, *cells])
dest = Path(sys.argv[2] if len(sys.argv) > 2 else "new_estimates.csv")
dest.write_bytes(out.getvalue().encode("utf-8"))
print("Extract SHA-256", hashlib.sha256(dest.read_bytes()).hexdigest())
