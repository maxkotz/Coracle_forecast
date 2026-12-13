import sys
import os
import glob
import subprocess
import numpy as np
import pandas as pd
from coracle_utils import LATEST_INIT,N_REAL,reef_weights
from impact import Impact

#Press table (user 2026-12-13): risk of severe bleaching (heat-driven bleaching >= 30%) per country, tuned k, % of the country's coral reef area (Allen Coral Atlas Coral/Algae):
# two periods: the coming 6 months (at risk in any of lead months 2-7 of the latest initialisation, 19's exposed_Bleaching30_*) and summer 2026 (at risk in any month of May-October 2026 from observed
# DHW, lead-0 k, as 112). Each country shows the period with the larger share at risk (user 2026-12-13; equal shares: summer 2026 in the Tropical Atlantic, the coming 6 months elsewhere), and the share
# without current warming of the same period (counterfactual forecast, or 112's observed DHW without warming: Tropical Atlantic only; the script stops if another province needs it)
# other provinces (Central Pacific, Red Sea & Arabia, Tropical Eastern Pacific, NW Pacific): no severe-bleaching forecast; the same status for Liberia to Benin (EXCLUDE, user 2026-12-13)
#Country = nearest Natural Earth admin-1 polygon (../Coracle/4_emissions_FaIR/04_reef_dependence_locations.py, as Coracle's country tables), with the changes in MERGE / NAMES; the French
#overseas departments are separate rows (they lie in both periods). Partly covered countries: shares refer to the covered part, * in the table; < 1% covered = not included.
#Input: data/pixel_metrics_<tag>_v2_mixed.csv, data/obs_dhw_nino_windows.parquet (88), data/obs_likelihood_2026_Caribbean.csv, data/location_countries.csv (coord_id, admin, admin1; copied from ../Coracle when missing)
#Output: press/<init>/tables/country_risk_severe_bleaching.{csv,tex,pdf}, _p<page>.jpg. Usage: python 113_country_risk_table.py [init]

INIT=sys.argv[1] if len(sys.argv)>1 else LATEST_INIT
FORECAST=["GBR","Coral_Triangle","Western_Indian_Ocean"]
#Shown for summer 2026 although the coming 6 months are larger (user 2026-12-13): the heat stress of the coming 6 months is carried over from autumn 2026 (DHW peak in Nov-Dec; Venezuela 92% of the area at risk), no new event
SUMMER=["Cabo Verde","Dominican Republic","Martinique (France)","Saint Lucia","Venezuela"]
EXCLUDE=["Liberia","Ivory Coast","Ghana","Togo","Benin"]
MERGE={"Netherlands":"Caribbean Netherlands","US Naval Base Guantanamo Bay":"Cuba","Hong Kong S.A.R.":"China","Macau S.A.R":"China","Somaliland":"Somalia",
	"Ashmore and Cartier Islands":"Australia","Coral Sea Islands":"Australia","Indian Ocean Territories":"Australia"}
NAMES={"The Bahamas":"Bahamas","East Timor":"Timor-Leste","Ivory Coast":"Côte d'Ivoire","Cape Verde":"Cabo Verde","United Republic of Tanzania":"Tanzania","Federated States of Micronesia":"Micronesia",
	"Spain":"Spain (Canary Islands)","Spratly Is.":"Spratly Islands (disputed)","La Réunion":"Réunion (France)","Mayotte":"Mayotte (France)","Martinique":"Martinique (France)",
	"Guadeloupe":"Guadeloupe (France)","French Southern and Antarctic Lands":"French Southern Territories","British Indian Ocean Territory":"British Indian Ocean Territory (Chagos)",
	"Saint Barthelemy":"Saint Barthélemy","Florida":"United States (Florida)","Hawaii":"United States (Hawaii)"}
AREA_FILE="data/location_countries.csv"
if not os.path.exists(AREA_FILE):
	pd.read_csv("../Coracle/model_outputs/reef_dependence_locations.csv")[["coord_id","admin","admin1"]].to_csv(AREA_FILE,index=False)

L=pd.read_csv("data/location_regions.csv")[["coord_id","region"]].merge(pd.read_csv(AREA_FILE),on="coord_id",validate="1:1").set_index("coord_id")
assert L.admin.notna().all()
L["w"]=reef_weights(L.index.values)
L=L[L.w>0]
L["country"]=L.admin.where(~L.admin.isin(["France","United States of America"]),L.admin1).replace(MERGE).replace(NAMES)
M=pd.read_csv("data/pixel_metrics_" + INIT + "_dGMT2025_coraltemp_v2_mixed.csv").set_index("coord_id")
O=pd.read_csv("data/obs_likelihood_2026_Caribbean.csv").set_index("coord_id")
at=(L.region=="Caribbean").values
inc=L.region.isin(FORECAST+["Caribbean"]).values
for k in ["fact","cf"]:
	L["next_" + k]=M["exposed_Bleaching30_" + k].reindex(L.index).where(inc).astype(float)
	L["summer_" + k]=O["k_" + k].reindex(L.index).astype(float)
#Observed summer 2026 in the other provinces: k rule on the observed monthly DHW, as 112 (which it must reproduce in the Tropical Atlantic)
D=pd.read_parquet("data/obs_dhw_nino_windows.parquet")
D=D[(D.month>="2026-05-01")&(D.month<="2026-10-01")].pivot(index="coord_id",columns="month",values="dhw").reindex(L.index[inc])
assert D.shape[1]==6
IM=Impact("v2_mixed")
eps=IM.draws(N_REAL,np.random.default_rng(42))
models=IM.model_of(D.index.values)
K=pd.read_csv("model_outputs/v2_mixed/t30/bleaching_agreement_k_regional_allyears.csv").query("lead==0").set_index("group").k
kk=pd.Series(models).map(K).values.astype(float)
hit=np.zeros(len(D),bool)
for m in D:
	B=np.clip(IM.bleach(np.broadcast_to(np.nan_to_num(D[m].values)[:,None],(len(D),N_REAL)),models,eps=eps),0,100)
	hit|=(B>=30).mean(1)>=kk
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
	"none":"No reefs at risk in " + SUM + " or " + NEXT}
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
		assert per=="next" or atl,c + ": summer 2026 is larger outside the Tropical Atlantic, run 112 for its counterfactual"
		r.update(at_risk_pct=share(per + "_fact"),at_risk_without_warming_pct=share(per + "_cf"),status=S[per] if max(a,b)>0 else S["none"],
			summer2026_pct=a,next6months_pct=b)
	rows.append(r)
T=pd.DataFrame(rows)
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
