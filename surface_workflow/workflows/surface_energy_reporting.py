"""Quiet, audited inspection and readable reports for the guided 09->05 workflow."""
import math
import os
import textwrap
import warnings
from pathlib import Path

import numpy as np


def inspect_analysis_result(workdir, role="result"):
    from .results import inspect_vasp_result

    with warnings.catch_warnings(record=True) as captured:
        warnings.simplefilter("always")
        result = inspect_vasp_result(workdir, role)
    issues = []
    for warning in captured:
        message = str(warning.message)
        potcar = warning.category.__name__ == "UnknownPotcarWarning"
        xml = message.startswith("Float overflow") or message.startswith("XML is malformed")
        if potcar or xml:
            issues.append({"category": warning.category.__name__, "message": message,
                           "kind": "xml_integrity" if xml else "potcar_identification"})
        else:
            warnings.warn_explicit(warning.message, warning.category, warning.filename, warning.lineno)
    result["parser_diagnostics"] = issues
    if any(item["kind"] == "xml_integrity" for item in issues):
        # Partial XML / overflow is not evidence of a trustworthy converged run.
        result["converged"] = False
        result["convergence_reason"] = "XML overflow/incomplete XML: convergence unconfirmed; excluded from guided analysis"
        result["warnings"].append(result["convergence_reason"])
    if result["energy"] is not None and not math.isfinite(float(result["energy"])):
        result["usable"] = False
        result["warnings"].append("Non-finite E0 cannot be analyzed.")
    return result


def adsorption_average(row, element, omega, *, substrate_element=None, substrate_mu=None, adsorbate_mu=None):
    delta = row["delta_composition"]
    count = int(delta.get(element, 0))
    pure = count > 0 and all(v == 0 for k,v in delta.items() if k != element)
    if substrate_element is not None:
        correction = -delta.get(substrate_element, 0)*substrate_mu
        corrected = row["base_energy_difference_ev"] + correction - count*adsorbate_mu
        return {"adsorbate_element":element,"adsorbate_count":max(count,0),
                "substrate_bulk_mu_ev_per_atom":substrate_mu,
                "substrate_bulk_correction_ev":correction,
                "bulk_compensated_adsorption_energy_ev":corrected,
                "adsorption_energy_ev_per_adsorbate":corrected/count if count>0 else None,
                "adsorption_normalization":"(E_candidate - s E_clean - DeltaN_A mu_A_bulk - DeltaN_B mu_B) / DeltaN_B; includes substrate defect cost when DeltaN_A != 0" if count>0 else "No added adsorbates; average undefined"}
    return {"adsorbate_element": element, "adsorbate_count": max(count, 0),
            "adsorption_energy_ev_per_adsorbate": float(omega)/count if pure else None,
            "adsorption_normalization": "DeltaOmega / added adsorbate count" if pure else
                "Not a pure adsorption change (clean/vacancy/mixed defect); per-adsorbate adsorption energy undefined"}


def endpoint_selection(energies, valid, count=10):
    indices = np.flatnonzero(valid)
    if not len(indices):
        return [], [], []
    low = np.argsort(energies[indices[0]], kind="stable")[:count].tolist()
    high = np.argsort(energies[indices[-1]], kind="stable")[:count].tolist()
    return sorted(set(low+high)), low, high


def _canvas(rows, title):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    paths = [str(r.get("workdir",r["label"])) for r in rows]
    try:
        common = os.path.commonpath(paths) if len(paths)>1 else str(Path(paths[0]).parent)
        if common in paths:
            common = str(Path(common).parent)
    except ValueError:
        common = ""
    lines = ["Structure ID -> calculation directory", "(relative to the common root in structure_index.csv)", ""]
    for row,path in zip(rows,paths):
        short = os.path.relpath(path,common) if common else path
        lines.extend(textwrap.wrap(f"{row['structure_id']:03d}  {short}", width=67,
                                   subsequent_indent="     ", break_long_words=True))
        lines.append("")
    height = max(6.5, len(lines)*.145+1.4)
    fig = plt.figure(figsize=(16,height),layout="constrained")
    grid = fig.add_gridspec(1,2,width_ratios=[1.35,1.0])
    ax = fig.add_subplot(grid[0]); table = fig.add_subplot(grid[1]); table.axis("off")
    ax.set_box_aspect(.72)
    table.text(0,1,"\n".join(lines),ha="left",va="top",fontsize=8.3,transform=table.transAxes)
    fig.suptitle(title,fontsize=13)
    ax.grid(alpha=.2)
    return fig,ax


def _save(fig, outdir, stem):
    import matplotlib.pyplot as plt
    files=[]
    for suffix in ("png","pdf"):
        path=Path(outdir)/f"{stem}.{suffix}"
        fig.savefig(path,dpi=190 if suffix=="png" else None,bbox_inches="tight")
        files.append(str(path))
    plt.close(fig)
    return files


def plot_phase_1d(outdir, label, values, rows, energies, valid, *, average=False):
    """Display endpoint-lowest ten at each end; never truncate the actual envelope/data."""
    from .surface_thermodynamics import _write_csv
    import matplotlib.pyplot as plt

    selected, poor, rich = endpoint_selection(energies,valid)
    if not selected:
        return []
    regions=minimum_regions(values,energies,valid,rows) if not average else []
    winner_ids={sid for region in regions for sid in region["structure_ids"]}
    winners={i for i,r in enumerate(rows) if r["structure_id"] in winner_ids}
    shown=[rows[i] for i in sorted(set(selected)|winners)]
    fig,ax=_canvas(shown, ("Bulk-compensated average adsorption energy" if average else "Surface phase diagram")+" | all structures; endpoint-lowest 10 emphasized")
    styles=["-","--","-.",":"]
    cmap=plt.get_cmap("tab10")
    for i in range(len(rows)):
        if i not in selected:
            ax.plot(values,np.where(valid,energies[:,i],np.nan),color="#a5b4c4",alpha=.5,linewidth=.65)
    for order,i in enumerate(selected):
        style=styles[(order//5)%4]
        ax.plot(values,np.where(valid,energies[:,i],np.nan),color=cmap(order%10),
                linestyle=style,linewidth=1.6,label=f"{rows[i]['structure_id']:03d}")
    envelope=np.full(len(values),np.nan)
    envelope[valid]=np.min(energies[valid],axis=1)
    if not average:
        knots=sorted({r[k] for r in regions for k in ("delta_mu_min_ev","delta_mu_max_ev")})
        minima=[min(np.interp(x,values[valid],energies[valid,i]) for i in range(len(rows))) for x in knots]
        ax.plot(knots,minima,color="black",linewidth=2.7,label="Minimum envelope (IDs annotated)")
        for index,region in enumerate(regions):
            x=(region["delta_mu_min_ev"]+region["delta_mu_max_ev"])/2
            y=float(np.interp(x,knots,minima))
            ids=region["structure_ids"]
            annotation="/".join(f"{i:03d}" for i in ids[:4])
            if len(ids)>4:
                annotation+=f" (+{len(ids)-4} tied; see CSV)"
            ax.annotate(annotation,(x,y),
                        xytext=(0,-18-12*(index%2)),textcoords="offset points",ha="center",fontsize=9,
                        bbox=dict(facecolor="white",alpha=.85,edgecolor="none"),arrowprops=dict(arrowstyle="-",color="black"))
        _write_csv(Path(outdir)/"minimum_envelope_structures.csv",regions)
        from ..summary import write_workflow_json
        write_workflow_json(Path(outdir)/"minimum_envelope_structures.json",regions)
    ax.set_xlabel(f"Delta mu({label}) (eV/atom)")
    ax.set_ylabel("Bulk-compensated adsorption energy (eV/adsorbate)" if average else "Relative surface grand potential (eV/$\\AA^2$)")
    ax.legend(loc="upper center",bbox_to_anchor=(.5,-.17),ncol=5,fontsize=8,frameon=False)
    # Keep a complete lookup, including candidates not shown in the plot.
    _write_csv(Path(outdir)/("adsorption_structure_index.csv" if average else "structure_index.csv"),[
        {"structure_id":r["structure_id"],"label":r["label"],"workdir":r["workdir"],
         "poor_lowest_10":i in poor,"rich_lowest_10":i in rich,"shown_in_phase_plot":True,"highlighted":i in selected}
        for i,r in enumerate(rows)])
    return _save(fig,outdir,"adsorption_energy_per_atom_vs_mu" if average else "surface_phase_diagram_1d")


def minimum_regions(values, energies, valid, rows):
    """Exact crossings for affine chemical-potential curves; retain ties."""
    valid_indices=np.flatnonzero(valid)
    if not len(valid_indices): return []
    lo,hi=values[valid_indices[0]],values[valid_indices[-1]]
    if hi==lo: return []
    slope=(energies[valid_indices[-1]]-energies[valid_indices[0]])/(hi-lo)
    intercept=energies[valid_indices[0]]-slope*lo
    cuts={float(lo),float(hi)}
    for i in range(len(rows)):
        for j in range(i):
            if abs(slope[i]-slope[j])>1e-14:
                x=(intercept[j]-intercept[i])/(slope[i]-slope[j])
                if lo<x<hi: cuts.add(float(x))
    regions=[]
    ordered=sorted(cuts)
    cuts=[ordered[0]]
    for cut in ordered[1:]:
        if cut-cuts[-1]>max(1e-12,(hi-lo)*1e-10):
            cuts.append(cut)
    for left,right in zip(cuts,cuts[1:]):
        e=intercept+slope*((left+right)/2)
        indices=np.flatnonzero(np.isclose(e,e.min(),rtol=0,atol=1e-10))
        ids=[rows[i]["structure_id"] for i in indices]
        if regions and regions[-1]["structure_ids"]==ids:
            regions[-1]["delta_mu_max_ev"]=right
        else:
            regions.append({"delta_mu_min_ev":left,"delta_mu_max_ev":right,"structure_ids":ids,
                            "workdirs":[rows[i]["workdir"] for i in indices]})
    return regions


def plot_fixed(outdir, rows, title):
    from .surface_thermodynamics import _write_csv

    selected=sorted(rows,key=lambda r:(r["delta_gamma_ev_per_a2"],r["structure_id"]))[:10]
    _write_csv(Path(outdir)/"structure_index.csv",[
        {"structure_id":r["structure_id"],"label":r["label"],"workdir":r["workdir"]} for r in rows])
    files=[]
    for stem,key,ylabel in (
        ("formation_energy_comparison","delta_omega_ev","Formation / adsorption grand potential (eV)"),
        ("surface_energy_comparison","gamma_average_ev_per_a2","Slab-average surface energy (eV/$\\AA^2$)"),
        ("adsorption_energy_per_atom","adsorption_energy_ev_per_adsorbate","Average adsorption energy (eV/adsorbate)"),
    ):
        shown=[r for r in rows if r.get(key) is not None]
        if not shown:
            continue
        fig,ax=_canvas([r for r in selected if r.get(key) is not None] or shown[:10],title+"\nAll structures; lowest 10 emphasized (full ID mapping in CSV)")
        x=np.arange(len(shown))
        chosen={r["structure_id"] for r in selected}
        ax.bar(x,[r[key] for r in shown],color=["#277da1" if r["structure_id"] in chosen else "#ccd8e2" for r in shown],width=.55)
        ax.axhline(0,color="black",linewidth=.7)
        step=max(1,len(shown)//20)
        ax.set_xticks(x[::step],[f"{r['structure_id']:03d}" for r in shown[::step]],rotation=45)
        ax.set_xlabel("Structure ID"); ax.set_ylabel(ylabel)
        if key=="gamma_average_ev_per_a2" and any(r.get("gamma_target_ev_per_a2") is not None for r in shown):
            ax.plot(x,[r.get("gamma_target_ev_per_a2",np.nan) for r in shown],"o--",color="#e76f51",label="Target face")
            ax.legend(loc="upper center",bbox_to_anchor=(.5,-.17),frameon=False)
        files.extend(_save(fig,outdir,stem))
    ads=[r for r in rows if r.get("adsorption_energy_ev_per_adsorbate") is not None]
    if len(ads)>=2:
        fig,ax=_canvas(ads[:10],title+"\nAll adsorption energies versus density; full ID mapping in CSV")
        for r in ads:
            x=r["adsorbate_count"]/r["surface_area_a2"]
            y=r["adsorption_energy_ev_per_adsorbate"]
            prominent=r["structure_id"] in {row["structure_id"] for row in selected}
            ax.scatter(x,y,s=40 if prominent else 18,color="#277da1" if prominent else "#ccd8e2")
            if prominent:
                ax.annotate(f"{r['structure_id']:03d}",(x,y),xytext=(4,5),textcoords="offset points")
        ax.set_xlabel("Adsorbate density (atoms/$\\AA^2$)")
        ax.set_ylabel("Average adsorption energy (eV/adsorbate)")
        files.extend(_save(fig,outdir,"adsorption_energy_vs_coverage"))
    return files
