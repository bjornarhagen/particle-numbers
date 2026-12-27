"""Render the README chart from the replay. Optional dependency matplotlib."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
data = json.loads((root/"traces.js").read_text().strip().removeprefix("window.twistData = ").removesuffix(";"))
paper, ink, muted, grid = "#f7f8f4", "#172c31", "#496368", "#d2dcda"
teal, rust = "#00695c", "#b5471d"
fig, panels = plt.subplots(1,2,figsize=(10.6,4.8),facecolor=paper)
fig.subplots_adjust(left=.07, right=.96, top=.70, bottom=.20, wspace=.22)
fig.text(.038,.885,"What keeps the loop open?",color=ink,fontsize=21,fontfamily="serif")
fig.text(.04,.805,"Length after a disturbance  ·  One-turn example, trial 19",color=muted,fontsize=12)
for ax, names, labels, offsets, title in zip(
        panels, [("stretch","squeeze"),("limited_tilt","free_tilt")],
        [("Stretched","Squeezed"),("Tilt resisted","Free tilt")],
        [(1.1,-1.5),(1.4,1.7)], ["Change the size", "Allow an extra direction"]):
    ax.set_facecolor(paper)
    ax.set_axisbelow(True)
    ax.set_xlim(0,200)
    ax.set_ylim(0,27)
    ax.set_xticks([0,50,100,150,200])
    ax.set_yticks([0,5,10,15,20,25])
    ax.grid(axis="y",color=grid,lw=.85)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,labelcolor=muted,pad=6)
    ax.set_title(title,loc="left",color=ink,fontsize=12,fontweight="bold",pad=6)
    ax.set_xlabel("Model time",color=muted,labelpad=9)
    for j,(case,label,dy) in enumerate(zip(names,labels,offsets)):
        points = data["19"][case]
        color = (teal,rust)[j]
        ax.plot([r[0] for r in points],[r[1] for r in points],color=color,lw=2.6)
        target = 14 if case != "free_tilt" else 108
        xx,yy = points[target][:2]
        ax.text(xx,yy+dy,label,color=color,fontsize=11,va="bottom" if dy>0 else "top")
        if case=="free_tilt":
            x,y = points[-1][:2]
            ax.plot([x],[y],"o",color=color,markersize=5)
            ax.text(x-6,y-.4,"Cutoff",ha="right",va="center",color=muted,fontsize=10)
fig.text(.038,.035,"Both tests use tension 0.04. The tilt tests use identical kicks. Time and length are in model units.",color=muted,fontsize=10)
fig.savefig(root/"recovery.png",dpi=150)
