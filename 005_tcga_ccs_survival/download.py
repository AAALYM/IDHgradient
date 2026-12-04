# Download public TCGA records from the cBioPortal API.
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import requests
base="https://www.cbioportal.org/api"
out=Path(__file__).resolve().parent
studies={"lgg":"lgg_tcga_pan_can_atlas_2018","gbm":"gbm_tcga_pan_can_atlas_2018"}
jobs={}
for k,s in studies.items():
    jobs[k+"_rna"]=(f"/molecular-profiles/{s}_rna_seq_v2_mrna/molecular-data",{"sampleListId":f"{s}_all","entrezGeneId":9973})
    for attribute in ("OS_MONTHS","OS_STATUS"):
        jobs[k+"_"+attribute]=(f"/studies/{s}/clinical-data",{"clinicalDataType":"PATIENT","attributeId":attribute,"pageSize":10000})
jobs["idh"]=("/studies/lgggbm_tcga_pub/clinical-data",{"clinicalDataType":"SAMPLE","attributeId":"IDH_STATUS","pageSize":10000})
def download(item):
    name,(path,params)=item
    response=requests.get(base+path,params=params,timeout=25)
    print(name,response.status_code,len(response.content),response.text[:120],flush=True)
    if response.ok:
        (out/f"{name}.json").write_bytes(response.content)
with ThreadPoolExecutor() as pool:
    list(pool.map(download,jobs.items()))
