#!/usr/bin/env python3
import csv, argparse
from pathlib import Path
p=argparse.ArgumentParser()
p.add_argument("--input",required=True);p.add_argument("--output-prefix",required=True);p.add_argument("--samples",help="optional comma-separated sample IDs matching columns")
a=p.parse_args()
with open(a.input) as f:
    r=csv.reader(f,delimiter="\t"); header=next(r)
    if header[0].startswith("#"): header[0]=header[0][1:]
    tax_names=header[:7]; sample_names=header[7:]
    keep={i:i for i,s in enumerate(sample_names)}
    if a.samples:
        wanted=set(a.samples.split(","))
        keep={i:s for i,s in enumerate(sample_names) if s in wanted}
        if not keep: raise SystemExit("no requested samples found")
    rows=[]
    for rec in r:
        if len(rec)!=len(header): continue
        vals=[float(rec[7+i]) for i in sorted(keep)]
        vals_nonzero=[x for x in vals if x>0]
        rows.append({
            "kingdom":rec[0],"phylum":rec[1],"class":rec[2],"order":rec[3],"family":rec[4],"genus":rec[5],"species":rec[6],
            "n_samples":len(vals),"mean_abundance":sum(vals)/len(vals),
            "median_nonzero":sorted(vals_nonzero)[len(vals_nonzero)//2] if vals_nonzero else 0,
            "max_abundance":max(vals),"prevalence_nonzero":sum(x>0 for x in vals)/len(vals),
            "prevalence_1e_5":sum(x>=1e-5 for x in vals)/len(vals),
            "prevalence_1e_4":sum(x>=1e-4 for x in vals)/len(vals),
            "prevalence_1e_3":sum(x>=1e-3 for x in vals)/len(vals),
        })
fields=list(rows[0])
for name, pred in [
    ("prevalence_ge0.2_mean_ge1e-5",lambda r:r["prevalence_nonzero"]>=.2 and r["mean_abundance"]>=1e-5),
    ("per_sample_ge1e-4_prevalence_ge0.5",lambda r:r["prevalence_1e_4"]>=.5),
    ("prevalence_ge0.8_mean_ge1e-4",lambda r:r["prevalence_nonzero"]>=.8 and r["mean_abundance"]>=1e-4),
]:
    sel=[r for r in rows if pred(r) and r["kingdom"] in {"Bacteria","Archaea"}]
    with open(f"{a.output_prefix}.{name}.tsv","w",newline="") as o:
        w=csv.DictWriter(o,fieldnames=fields,delimiter="\t",lineterminator="\n");w.writeheader();w.writerows(sorted(sel,key=lambda x:x["mean_abundance"],reverse=True))
    with open(f"{a.output_prefix}.{name}.species.txt","w") as o:
        for r in sorted(sel,key=lambda x:x["mean_abundance"],reverse=True):o.write(r["species"]+"\n")
with open(a.output_prefix+".summary.tsv","w",newline="") as o:
    w=csv.DictWriter(o,fieldnames=fields,delimiter="\t",lineterminator="\n");w.writeheader();w.writerows(sorted(rows,key=lambda x:x["mean_abundance"],reverse=True))
print(f"rows={len(rows)} samples={len(keep)}")
for name, pred in [
    ("prevalence_ge0.2_mean_ge1e-5",lambda r:r["prevalence_nonzero"]>=.2 and r["mean_abundance"]>=1e-5),
    ("per_sample_ge1e-4_prevalence_ge0.5",lambda r:r["prevalence_1e_4"]>=.5),
    ("prevalence_ge0.8_mean_ge1e-4",lambda r:r["prevalence_nonzero"]>=.8 and r["mean_abundance"]>=1e-4)]:
    print(name,sum(1 for r in rows if pred(r)))
