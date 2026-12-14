import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","utils"))   #run from the repository root
import glob
import subprocess
import numpy as np
import pandas as pd
import cartopy.io.shapereader as shapereader
from config import LATEST_INIT,N_REAL
from coracle_utils import load_forecast_metrics,reef_weights
from impact import Impact,forecast_draws,fraction_reaching,k_of

#Press table: % of each country's coral reef area at risk of severe bleaching (heat-driven bleaching >= 30%, tuned k), with and without current global warming, in one of two periods: the
#coming six months (any of lead months 2-7 of the forecast) or summer 2026 (any month of May-October 2026, observed DHW). Each country shows the period with the larger share (equal shares:
#summer 2026 in the Tropical Atlantic, the coming six months elsewhere; exceptions in SUMMER). Countries without a severe-bleaching forecast are listed as not included; partly covered
#countries refer to the covered part (* in the table below 90%; below 1% not included).
#Countries with reef locations but no mapped Coral/Algae area are also listed as not included; sovereign countries without reef locations (Natural Earth 1:50m) as having no mapped warm-water coral reefs.
#Country = nearest Natural Earth admin-1 polygon (data/location_countries.csv, from the Coracle repository), French overseas departments as separate rows.
#Usage: python press/country_risk_table.py [init] -> press/<init>/tables/country_risk_severe_bleaching.{csv,tex,pdf}, _p<page>.jpg

INIT=sys.argv[1] if len(sys.argv)>1 else LATEST_INIT
FORECAST=["GBR","Coral_Triangle","Western_Indian_Ocean"]
#Shown for summer 2026 although the coming 6 months are larger: the heat stress of the coming 6 months is carried over from autumn 2026 (DHW peak in Nov-Dec; Venezuela 92% of the area at risk), no new event
SUMMER=["Cabo Verde","Dominican Republic","Martinique (France)","Saint Lucia","Venezuela"]
#Not shown (status "not included"): five mainland countries of the Gulf of Guinea
EXCLUDE=["Liberia","Ivory Coast","Ghana","Togo","Benin"]
MERGE={"Netherlands":"Caribbean Netherlands","US Naval Base Guantanamo Bay":"Cuba","Hong Kong S.A.R.":"China","Macau S.A.R":"China","Somaliland":"Somalia",
	"Ashmore and Cartier Islands":"Australia","Coral Sea Islands":"Australia","Indian Ocean Territories":"Australia"}
NAMES={"The Bahamas":"Bahamas","East Timor":"Timor-Leste","Ivory Coast":"Côte d'Ivoire","Cape Verde":"Cabo Verde","United Republic of Tanzania":"Tanzania","Federated States of Micronesia":"Micronesia",
	"Spain":"Spain (Canary Islands)","Spratly Is.":"Spratly Islands (disputed)","La Réunion":"Réunion (France)","Mayotte":"Mayotte (France)","Martinique":"Martinique (France)",
	"Guadeloupe":"Guadeloupe (France)","French Southern and Antarctic Lands":"French Southern Territories","British Indian Ocean Territory":"British Indian Ocean Territory (Chagos)",
	"Saint Barthelemy":"Saint Barthélemy","Sao Tome and Principe":"São Tomé and Príncipe","São Tomé and Principe":"São Tomé and Príncipe",
	"Republic of Serbia":"Serbia","eSwatini":"Eswatini","Vatican":"Vatican City","Turkey":"Türkiye","France":"France (mainland)","Netherlands":"Netherlands (mainland)",
	"United Kingdom":"United Kingdom (mainland)","Florida":"United States (Florida)","Hawaii":"United States (Hawaii)"}

L=pd.read_csv("data/location_regions.csv")[["coord_id","region"]].merge(pd.read_csv("data/location_countries.csv"),on="coord_id",validate="1:1").set_index("coord_id")
assert L.admin.notna().all()
L["w"]=reef_weights(L.index.values)
L["country"]=L.admin.where(~L.admin.isin(["France","United States of America"]),L.admin1).replace(MERGE).replace(NAMES)
ADMIN=set(L.admin)
unmapped=sorted(set(L.country[L.w==0])-set(L.country[L.w>0]))          #reef locations, but no mapped Coral/Algae area
L=L[L.w>0]
M=load_forecast_metrics(INIT).set_index("coord_id")
O=pd.read_csv("data/obs_likelihood_2026_Caribbean.csv").set_index("coord_id")
at=(L.region=="Caribbean").values
inc=L.region.isin(FORECAST+["Caribbean"]).values
for k in ["fact","cf"]:
	L["next_" + k]=M["exposed_Bleaching30_" + k].reindex(L.index).where(inc).astype(float)
	L["summer_" + k]=O["k_" + k].reindex(L.index).astype(float)
#Observed summer 2026 in the other provinces: tuned k on the observed monthly DHW (must reproduce 4_forecast/05 in the Tropical Atlantic)
D=pd.read_parquet("data/obs_dhw_2026.parquet")
D=D[(D.month>="2026-05-01")&(D.month<="2026-10-01")].pivot(index="coord_id",columns="month",values="dhw").reindex(L.index[inc])
assert D.shape[1]==6
IM=Impact()
eps=forecast_draws(IM)
models=IM.model_of(D.index.values)
kk=k_of("Bleaching",30,models,0)
hit=np.zeros(len(D),bool)
for m in D:
	hit|=fraction_reaching(IM,np.broadcast_to(np.nan_to_num(D[m].values)[:,None],(len(D),N_REAL)),models,eps,[30])[30]>=kk
assert (hit[at[inc]]==L.summer_fact[at].astype(bool)).all()
L.loc[inc,"summer_fact"]=hit.astype(float)
assert L.loc[inc,["next_fact","next_cf","summer_fact"]].notna().all().all()
for name,m,per in [("GBR + Coral Triangle + Western Indian Ocean",inc&~at,"next"),("Tropical Atlantic",at,"summer")]:
	print(name,"% at risk:",[round(100*(L.w[m]@L.loc[m,per + "_" + k])/L.w[m].sum(),1) for k in ["fact","cf"]])
inc&=~L.admin.isin(EXCLUDE).values
L["inc"]=inc

w0=pd.Period(INIT,"M")
SUM="May–October 2026"
NEXT=(w0+1).strftime("%B %Y") + "–" + (w0+6).strftime("%B %Y")
S={"next":"Risk of severe bleaching in " + NEXT,"summer":"Risk of severe bleaching in " + SUM,"out":"Not included in the forecast due to data availability",
	"noreef":"Not included due to no mapped warm-water coral reefs","none":"No reefs at risk in " + SUM + " or " + NEXT}
NOTE_COV=90          #countries with less than this % of their reef area included get the note; < 1% = not included
rows=[]
for c,d in L.groupby("country"):
	e=d[d.inc]
	cov=100*e.w.sum()/d.w.sum()
	r=dict(country=c,at_risk_pct=np.nan,at_risk_without_warming_pct=np.nan,status=S["out"],reef_area_km2=d.w.sum(),reef_area_covered_pct=cov)
	if cov>=1:
		share=lambda k:100*(e.w@e[k])/e.w.sum()
		a,b=share("summer_fact"),share("next_fact")
		atl=(e.region=="Caribbean").all()
		tie=abs(a-b)<1e-6
		per="summer" if (a>b and not tie) or (tie and atl) or c in SUMMER else "next"
		assert per=="next" or atl,c + ": summer 2026 is larger outside the Tropical Atlantic, its counterfactual is missing (4_forecast/05)"
		r.update(at_risk_pct=share(per + "_fact"),at_risk_without_warming_pct=share(per + "_cf"),status=S[per] if max(a,b)>0 else S["none"],
			summer2026_pct=a,next6months_pct=b)
	rows.append(r)
#Countries without reefs: sovereign countries without any reef location; the European parts of France, the Netherlands and the United Kingdom, whose overseas territories have their own rows
NE=[x.attributes for x in shapereader.Reader(shapereader.natural_earth("50m","cultural","admin_0_countries")).records()]
sov=[x["ADMIN"] for x in NE if x["TYPE"] in ["Sovereign country","Sovereignty"] or x["ADMIN"] in ["Denmark","Finland","France","Netherlands","United Kingdom","Kosovo","Palestine"]]
have=set(r["country"] for r in rows)|set(unmapped)
noreef=sorted(NAMES.get(a,a) for a in sov if a!="Northern Cyprus" and (a not in ADMIN or a in ["France","Netherlands"]) and NAMES.get(a,a) not in have)
for cs,st in [(unmapped,"out"),(noreef,"noreef")]:
	rows+=[dict(country=c,at_risk_pct=np.nan,at_risk_without_warming_pct=np.nan,status=S[st],reef_area_km2=0.0,reef_area_covered_pct=np.nan) for c in cs]
T=pd.DataFrame(rows)
assert T.country.is_unique
assert T.country.isin(SUMMER).sum()==len(SUMMER)
T["partly_included"]=T.at_risk_pct.notna()&(T.reef_area_covered_pct<NOTE_COV)
T=T.iloc[T.country.str.normalize("NFD").str.encode("ascii","ignore").str.decode("ascii").argsort()].reset_index(drop=True)

OUT="press/" + INIT + "/tables/"
os.makedirs(OUT,exist_ok=True)
name=OUT + "country_risk_severe_bleaching"
T.round(2).to_csv(name + ".csv",index=False,encoding="utf-8-sig")
pd.set_option("display.width",250,"display.max_rows",300)
print(T.round(1).to_string(index=False))
print(T.status.value_counts().to_string())

f=lambda v:"--" if pd.isna(v) else "$<$1" if 0<v<0.5 else "$>$99" if 99.5<=v<100-1e-6 else format(v,".0f")
def line(t):
	return " & ".join([t.country + ("\\textsuperscript{*}" if t.partly_included else ""),f(t.at_risk_pct),f(t.at_risk_without_warming_pct),t.status]) + r" \\"
head=r"""\toprule
\textbf{Country or territory} & \textbf{\shortstack{Reefs at risk of\\severe bleaching\\(\% of reef area)}} & \textbf{\shortstack{Without current\\global warming\\(\% of reef area)}} & \textbf{Status} \\
\midrule
"""
tex=r"""\documentclass[9pt,a4paper]{extarticle}
\usepackage[T1]{fontenc}
\usepackage[utf8]{inputenc}
\usepackage[margin=1.8cm]{geometry}
\usepackage{booktabs,longtable,helvet}
\renewcommand{\familydefault}{\sfdefault}
\pagestyle{empty}
\begin{document}
\footnotesize
\begin{longtable}{lccl}
""" + head + r"""\endfirsthead
""" + head + r"""\endhead
\bottomrule
\endfoot
""" + "\n".join(line(t) for _,t in T.iterrows()) + r"""
\end{longtable}
\noindent\textsuperscript{*} Less than """ + str(NOTE_COV) + r"""\% of the country's reef area is included in the forecast; percentages refer to the included part.
\end{document}
"""
open(name + ".tex","w").write(tex)
for _ in range(3):          #longtable column widths
	subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory",OUT,name + ".tex"],check=True,stdout=subprocess.DEVNULL)
for x in glob.glob(name + "_p*.jpg"):
	os.remove(x)
subprocess.run(["pdftoppm","-jpeg","-r","200",name + ".pdf",name + "_p"],check=True)
for x in glob.glob(name + "_p-*.jpg"):
	os.rename(x,x.replace("_p-","_p"))
for x in ["aux","log"]:
	os.remove(name + "." + x)
print("Saved",name + ".{csv,tex,pdf}, _p*.jpg")
