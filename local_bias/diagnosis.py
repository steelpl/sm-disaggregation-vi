"""Separate excess correction magnitude from the sign of blind spatial alignment."""
import sys
from base import labels,publish,Path,np,pd,OUT
from score import data
from evaluate import moments
from model import NAMES

COMPARE=[('combined','common'),('combined','land'),('vi','common'),('soil','common'),
         ('terrain','common'),('land','common'),('separate','common'),('soil_vi','common')]


def main(base):
    tbl=labels(base)
    t=tbl[tbl.role!='donor']
    stats={}
    for a in t.itertuples():
        p,y,v,_,_=data(base,a.cell)
        for scope in ['spatial','within9']:
            e=moments(p,y,v,scope)[0]
            ok=np.isfinite(e[:,0])
            if not ok.any():continue
            mse=e[ok].mean(0)
            for m,ref in COMPARE:
                i,j=NAMES.index(m),NAMES.index(ref)
                shift=(v[:,:,i]-v[:,:,j])[:,:,None]
                squared=moments(p,0.*y,shift,scope)[0][ok,0].mean()
                cov=.5*(mse[j]+squared-mse[i])
                stats[a.site,scope,m,ref]=[mse[j],mse[i],squared,cov]
    rows=[]
    for name in ['external','repeat','SNOTEL','SOILSCAPE','XMS-CAT']:
        sub=t[(t.role==name)|(t.network==name)].site
        for scope in ['spatial','within9']:
            for m,ref in COMPARE:
                vals=[stats[s,scope,m,ref] for s in sub if (s,scope,m,ref) in stats]
                if not vals:continue
                baseline,observed,penalty,align=np.mean(vals,0)
                assert penalty>0
                rows.append(dict(group=name,scope=scope,model=m,reference=ref,parents=len(vals),
                   alignment_contribution=2*align/baseline,size_cost=penalty/baseline,
                   skill=1-observed/baseline,rms_correction=np.sqrt(penalty),
                   contrast_correlation=align/np.sqrt(baseline*penalty),
                   individual_parents_improved=sum(x[1]<x[0] for x in vals)))
    d=pd.DataFrame(rows)
    np.testing.assert_allclose(d.skill,d.alignment_contribution-d.size_cost,atol=1.e-12)
    q=pd.read_csv(OUT/'scores.csv')
    for row in d.query("group=='external'").itertuples():
        selected=q[(q.model==row.model)&(q.reference==row.reference)&(q.scope==row.scope)&(q.period=='summer')]
        assert abs(selected.skill.item()-row.skill)<1.e-9
    publish(d,'alignment')
    print(d.query("group=='external'").round(5).to_string(index=False))


if __name__=='__main__':main(Path(sys.argv[1]))
