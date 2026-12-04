# Join primary-tumor RNA and survival by patient, and IDH by tumor sample.
from pathlib import Path
import pandas as pd
out=Path(__file__).resolve().parent
idh=pd.read_json(out/"idh.json")[["sampleId","value"]].rename(columns={"value":"idh"})
parts=[]
for study in ("lgg","gbm"):
    rna=pd.read_json(out/f"{study}_rna.json")[["sampleId","patientId","value"]]
    rna=rna.loc[rna.sampleId.str.split("-").str[3].str.startswith("01")].rename(columns={"value":"ccs"})
    for attr in ("OS_MONTHS","OS_STATUS"):
        clinical=pd.read_json(out/f"{study}_{attr}.json")[["patientId","value"]]
        rna=rna.merge(clinical.rename(columns={"value":attr}),on="patientId",validate="one_to_one")
    parts.append(rna.assign(study=study.upper()))
data=pd.concat(parts,ignore_index=True).merge(idh,on="sampleId",how="left",validate="one_to_one")
data["months"]=pd.to_numeric(data.OS_MONTHS,errors="coerce")
data["event"]=data.OS_STATUS.map({"0:LIVING":0,"1:DECEASED":1})
data=data.dropna(subset=["ccs","months","event"])
assert data.patientId.is_unique
data.to_csv(out/"cohort.csv",index=False)
print(data.groupby(["study","idh"],dropna=False).event.agg(["size","sum"]))
