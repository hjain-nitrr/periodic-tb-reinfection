"""Verify the 75 incidence rates against WHO's Global tuberculosis report 2025.
Requires pyreadr, pandas and numpy. Supply the archived est.rda as argument
for offline verification. Otherwise the file is retrieved in a temporary folder.
"""
from pathlib import Path
import hashlib, sys, tempfile, urllib.request
import pyreadr
import numpy as np
import pandas as pd
source = "https://raw.githubusercontent.com/GTB-TME/gtbreport2025/666088cac1e20dd1e9e52016ea857a9c48e0ba8d/inc_mort/analysis/est.rda"
with tempfile.TemporaryDirectory() as tmp:
    if len(sys.argv)>1:
        data = Path(sys.argv[1])
    else:
        data = Path(tmp)/"est.rda"
        urllib.request.urlretrieve(source, data)
    assert hashlib.sha256(data.read_bytes()).hexdigest()=="4639b9f878b6a1ec487a18e5fab13a2ca46d1aa5855fbd1d21d055e4929ccd10"
    df = pyreadr.read_r(str(data))["est"]
panel = pd.read_csv(Path(__file__).with_name("five_countries.csv")).set_index("year").loc[2010:2024]
rates = df.pivot(index="year",columns="iso3",values="inc").loc[panel.index,panel.columns].to_numpy()
reported = np.where(rates>=1000,np.round(rates/10)*10,np.round(rates))
assert np.array_equal(reported,panel.to_numpy())
print("All 75 entries agree at the published precision.")
