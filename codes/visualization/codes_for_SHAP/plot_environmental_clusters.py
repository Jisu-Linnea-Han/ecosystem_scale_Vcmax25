"""Create an offline cluster explorer and exportable profiles from report CSVs.

Usage: python plot_environmental_clusters.py /path/to/environmental_clusters
"""

import json
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def build_report(directory):
    directory = Path(directory)
    sites = pd.read_csv(directory / "site_cluster_membership.csv")
    summary = pd.read_csv(directory / "cluster_summary.csv")
    counts = pd.read_csv(directory / "cluster_by_fold.csv", index_col=0)
    y = np.arange(len(summary))

    fig, axes = plt.subplots(1, 4, figsize=(14, 11), sharey=True,
                             gridspec_kw={"width_ratios": [1.1, 1.1, 1.2, 1]})
    for ax, low, high, label in [
        (axes[0], "elevation_min", "elevation_max", "Elevation (m)"),
        (axes[1], "Tair_min", "Tair_max", "Mean air temperature (°C)"),
    ]:
        ax.hlines(y, summary[low], summary[high], color="#467393", linewidth=3)
        column = "elevation" if low == "elevation_min" else "Tair_mean"
        means = sites.groupby("cluster")[column].mean().reindex(summary.cluster)
        ax.scatter(means, y, s=13, color="#24485f")
        ax.set_xlabel(label)
        ax.grid(axis="x", alpha=.2)
    axes[0].set_yticks(y, [f"C{r.cluster:02d}  {r.PFT}  (n={r.n})"
                            for r in summary.itertuples()])
    axes[0].set_ylim(len(summary) - .5, -.5)
    axes[2].barh(y, summary.max_separation_km, color="#b98456", height=.55)
    axes[2].set_xlabel("Maximum separation (km)")
    axes[2].set_xticks([0, 5000, 10000, 15000], ["0", "5,000", "10,000", "15,000"])
    axes[2].tick_params(axis="x", labelsize=8)
    axes[2].grid(axis="x", alpha=.2)
    axes[3].imshow(counts.to_numpy(), aspect="auto", cmap="Blues", vmin=0, vmax=2)
    axes[3].set_xticks(range(5), range(1, 6))
    axes[3].set_xlabel("Validation fold")
    for i in range(len(summary)):
        for j in range(5):
            v = int(counts.iloc[i, j])
            axes[3].text(j, i, str(v), ha="center", va="center", fontsize=8,
                         color="white" if v == 2 else "#223344")
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_title("Within-cluster range", fontsize=11)
    axes[1].set_title("Within-cluster range", fontsize=11)
    axes[2].set_title("Geographic extent", fontsize=11)
    axes[3].set_title("Sites per fold", fontsize=11)
    fig.suptitle("Environmental clusters — 134 sites in 30 pools\n"
                 "Lines show min–max ranges; dots show means", fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, .97))
    fig.savefig(directory / "cluster_profiles.png", dpi=160, bbox_inches="tight")
    fig.savefig(directory / "cluster_profiles.pdf", bbox_inches="tight")
    plt.close(fig)

    table = summary[["cluster", "n", "PFT", "sites", "elevation_min",
                     "elevation_max", "Tair_min", "Tair_max", "max_separation_km"]]
    table = table.rename(columns={"cluster": "Cluster", "n": "Sites (n)",
        "sites": "Site IDs", "elevation_min": "Min elevation (m)",
        "elevation_max": "Max elevation (m)", "Tair_min": "Min Tair (°C)",
        "Tair_max": "Max Tair (°C)", "max_separation_km": "Maximum separation (km)"})
    table_html = table.to_html(index=False, float_format=lambda v: f"{v:.1f}",
                               classes="summary", border=0)
    payload = json.dumps(sites.to_dict(orient="records"), allow_nan=False).replace("</", "<\\/")
    template = r'''<!doctype html>
<html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Environmental cluster explorer</title>
<style>
body{font:15px system-ui,sans-serif;color:#213444;margin:24px auto;max-width:1450px;padding:0 20px;background:#fafbfc}
h1{font-size:27px}p{line-height:1.55}.controls{display:flex;gap:16px;align-items:center;flex-wrap:wrap;margin:20px 0}
select,button{font:inherit;padding:7px;border:1px solid #bbc9d2;border-radius:5px;background:white}
.charts{display:grid;grid-template-columns:1fr 1fr;gap:16px}.panel{background:white;border:1px solid #d5dfe5;border-radius:8px;padding:10px}
svg{width:100%;height:auto}table{border-collapse:collapse;background:white;width:100%;font-size:13px}th,td{padding:8px;border-bottom:1px solid #dde4e9;text-align:left}th{position:sticky;top:0;background:#eef3f7}tr:hover{background:#eef5fc}
.scroll{overflow:auto;max-height:580px;margin:16px 0}.note{color:#53697a}.selected{font-weight:600}#summary{max-width:1100px}
@media(max-width:850px){.charts{grid-template-columns:1fr}}
</style>
<h1>Environmental clusters: 134 sites · 30 pools · 5 folds</h1>
<p>Choose a cluster to inspect its sites in geographic and environmental space. Hover over a point for site details.
Cluster numbers C01–C30 correspond to code pool IDs 0–29. Fold labels here run from 1 to 5.</p>
<p class="note">Pools use geography, elevation, PFT and mean air temperature, with at most 10 members.
Sites from each pool are spread across validation folds. The distance measure imposes no maximum geographic separation;
some pools span continents. Six pools contain only one site.</p>
<div class="controls"><label>Cluster <select id="cluster"><option value="all">All 30 clusters</option></select></label>
<label>Color by <select id="color"><option value="cluster">Cluster</option><option value="fold">Validation fold</option></select></label>
<label><input id="zoom" type="checkbox" checked>Zoom to selected cluster</label></div>
<p id="summary" class="selected"></p>
<div class="charts"><div class="panel"><svg id="geo" viewBox="0 0 650 390" aria-label="Site longitude and latitude"></svg></div>
<div class="panel"><svg id="env" viewBox="0 0 650 390" aria-label="Site temperature and elevation"></svg></div></div>
<h2>Selected sites</h2><div class="scroll"><table><thead><tr><th>Site</th><th>Cluster</th><th>Fold</th><th>PFT</th><th>Latitude</th><th>Longitude</th><th>Elevation (m)</th><th>Tair (°C)</th></tr></thead><tbody id="members"></tbody></table></div>
<h2>All cluster memberships and ranges</h2><p>Click a row to inspect that cluster.</p><div class="scroll" id="all">__TABLE__</div>
<p class="note">Seed 4147. Full site metadata and assignments are in site_cluster_membership.csv; numeric summaries are in cluster_summary.csv.
This file is self-contained and works without internet access.</p>
<script>
const data=__DATA__;
const selector=document.getElementById('cluster');
const clusterIds=[...new Set(data.map(d=>d.cluster))].sort((a,b)=>a-b);
const cname=n=>'C'+String(n).padStart(2,'0');
for(const k of clusterIds){const o=document.createElement('option');const g=data.filter(d=>d.cluster===k);o.value=k;o.textContent=cname(k)+' · '+g.length+' sites · '+[...new Set(g.map(d=>d.PFT))].join('/');selector.appendChild(o);}
const ns='http://www.w3.org/2000/svg';
function element(tag,attributes={},text=null){const e=document.createElementNS(ns,tag);for(const [k,v] of Object.entries(attributes))e.setAttribute(k,v);if(text!==null)e.textContent=text;return e;}
function color(d){if(document.getElementById('color').value==='fold')return ['#2166ac','#d95f02','#268a43','#984ea3','#c73650'][d.fold_display-1];return `hsl(${(d.cluster*137.508)%360} 62% 42%)`;}
function extent(rows,key,pad){const v=rows.map(d=>d[key]);const lo=Math.min(...v),hi=Math.max(...v),p=Math.max((hi-lo)*.1,pad);return [lo-p,hi+p];}
function plot(id,rows,xkey,ykey,xlabel,ylabel,minpad){const svg=document.getElementById(id);svg.replaceChildren();const single=selector.value!=='all';const focused=single&&document.getElementById('zoom').checked;
const range=focused?rows:data;const xr=extent(range,xkey,minpad[0]),yr=extent(range,ykey,minpad[1]);
const x=v=>65+(v-xr[0])/(xr[1]-xr[0])*550,y=v=>335-(v-yr[0])/(yr[1]-yr[0])*290;
svg.appendChild(element('rect',{x:65,y:45,width:550,height:290,fill:'#fcfdff',stroke:'#aebdca'}));
for(let t=0;t<=5;t++){const xv=xr[0]+t*(xr[1]-xr[0])/5,yv=yr[0]+t*(yr[1]-yr[0])/5;
svg.appendChild(element('line',{x1:x(xv),x2:x(xv),y1:45,y2:335,stroke:'#e1e8ee'}));svg.appendChild(element('line',{x1:65,x2:615,y1:y(yv),y2:y(yv),stroke:'#e1e8ee'}));
svg.appendChild(element('text',{x:x(xv),y:354,'text-anchor':'middle','font-size':11},xv.toFixed(xkey==='Tair_mean'?1:0)));
svg.appendChild(element('text',{x:56,y:y(yv)+4,'text-anchor':'end','font-size':11},yv.toFixed(0)));}
svg.appendChild(element('text',{x:340,y:383,'text-anchor':'middle','font-size':13},xlabel));svg.appendChild(element('text',{x:65,y:25,'font-size':14,'font-weight':600},ylabel));
const draw=focused?rows:[...data.filter(d=>!rows.includes(d)),...rows];for(const d of draw){const active=rows.includes(d);const circle=element('circle',{cx:x(d[xkey]),cy:y(d[ykey]),r:active?6:3,fill:active?color(d):'#d6dee4',opacity:active?0.86:0.4,stroke:'white','stroke-width':1});
circle.appendChild(element('title',{},`${d.sitecode} | ${cname(d.cluster)} | fold ${d.fold_display}\n${d.PFT} | ${d.elevation.toFixed(0)} m | ${d.Tair_mean.toFixed(1)} °C\n${d.Latitude.toFixed(3)}, ${d.Longitude.toFixed(3)}`));svg.appendChild(circle);
if(single&&active)svg.appendChild(element('text',{x:x(d[xkey])+7,y:y(d[ykey])-7,'font-size':10},d.sitecode));}}
function render(){const rows=data.filter(d=>selector.value==='all'||d.cluster===Number(selector.value));
document.getElementById('summary').textContent=selector.value==='all'?'All sites; select a cluster for membership and detailed ranges.':cname(Number(selector.value))+' — '+rows.map(d=>d.sitecode).join(', ');
plot('geo',rows,'Longitude','Latitude','Longitude (degrees)','Latitude (degrees)',[1,1]);plot('env',rows,'Tair_mean','elevation','Mean air temperature (°C)','Elevation (m)',[.5,50]);
const body=document.getElementById('members');body.replaceChildren();for(const d of [...rows].sort((a,b)=>a.cluster-b.cluster||a.sitecode.localeCompare(b.sitecode))){const tr=document.createElement('tr');for(const value of [d.sitecode,cname(d.cluster),d.fold_display,d.PFT,d.Latitude.toFixed(3),d.Longitude.toFixed(3),d.elevation.toFixed(0),d.Tair_mean.toFixed(1)]){const td=document.createElement('td');td.textContent=value;tr.appendChild(td);}body.appendChild(tr);}}
for(const id of ['cluster','color','zoom'])document.getElementById(id).addEventListener('change',render);
for(const row of document.querySelectorAll('#all tbody tr')){row.style.cursor='pointer';row.addEventListener('click',()=>{selector.value=row.cells[0].textContent.trim();render();window.scrollTo({top:0,behavior:'smooth'});});}render();
</script></html>'''
    (directory / "cluster_explorer.html").write_text(
        template.replace("__TABLE__", table_html).replace("__DATA__", payload)
    )
    markdown = ["| Cluster | n | PFT | Sites |", "|---|---:|---|---|"]
    for r in summary.itertuples():
        markdown.append(f"| C{r.cluster:02d} | {r.n} | {r.PFT} | {r.sites} |")
    (directory / "cluster_memberships.md").write_text("\n".join(markdown) + "\n")
    print("Created cluster_explorer.html, cluster_profiles.png/.pdf, cluster_memberships.md")


if __name__ == "__main__":
    build_report(sys.argv[1])
