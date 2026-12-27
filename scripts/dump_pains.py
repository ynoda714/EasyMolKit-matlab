# dump_pains.py - Inspect FilterCatalogEntry for SMARTS
import json
from rdkit.Chem.FilterCatalog import FilterCatalogParams, FilterCatalog
from rdkit import Chem

params = FilterCatalogParams()
params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
cat = FilterCatalog(params)

e0 = cat.GetEntryWithIdx(0)
print("description: " + e0.GetDescription())
props = list(e0.GetPropList())
print("props: " + str(props))
for p in props:
    print("  " + p + " = " + str(e0.GetProp(p)))
# Serialize returns bytes
ser = e0.Serialize()
print("serialize type: " + str(type(ser)))
print("serialize[:200]: " + str(ser[:200]))