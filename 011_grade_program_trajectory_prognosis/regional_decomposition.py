"""Regional Grade contrasts and descriptive composition/activity decomposition."""
import argparse
from common import *

def run(src,out):
    p=pd.read_csv(src/"patient_region_program.tsv",sep="\t",dtype={"patient_id":str})
    m=pd.read_csv(src/"clinical.tsv",sep="\t",dtype={"patient_id":str})
    p=p.merge(m[["patient_id","grade"]],on="patient_id",validate="many_to_one")
    rows=[]
    for key,d in p.groupby(["lineage","method","fit_id","region_id","program_id"]):
        lo=d[d.grade.eq(2)];hi=d[d.grade.isin([3,4])]
        test=compare(lo.mean_usage,hi.mean_usage)
        r=dict(zip(["lineage","method","fit_id","region_id","program_id"],key),**test)
        if min(len(lo),len(hi))>=3:
            # Occupancy and expression on shared supported patients. Use an
            # occupancy-weighted mean so the two terms exactly decompose the
            # difference of mean region contributions within these subsets.
            f0,f1=lo.occupancy.mean(),hi.occupancy.mean()
            u0=np.average(lo.mean_usage,weights=lo.occupancy)
            u1=np.average(hi.mean_usage,weights=hi.occupancy)
            comp=(f1-f0)*(u1+u0)/2
            activity=(u1-u0)*(f1+f0)/2
            r.update(f_low=f0,f_high=f1,u_low=u0,u_high=u1,composition_component=comp,activity_component=activity,region_contribution_difference=f1*u1-f0*u0)
        rows.append(r)
    r=pd.DataFrame(rows)
    if r.empty:raise ValueError("No supported regions")
    r["q"]=r.groupby(["lineage","method","fit_id"]).p.transform(bh)
    r["interpretation"]="supported_region_only_not_full_lineage_decomposition"
    write(r,out,"regional_grade_decomposition.tsv")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--features",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args();run(a.features,a.out)
