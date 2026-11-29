#!/usr/bin/env python3
"""
bind2csv.py -- parse the output of YAeHMOP `bind` (foo.bind.out, foo.bind.band
and, if present, the foo.bind.meta.json written by poscar2bind.py) and write

  foo_bands.csv      x (1/A), kx ky kz (fractional), E_1 ... E_n (eV)
  foo_bands_ticks.csv  x position and label of the special points
  foo_dos.csv        E, total DOS, projected DOS (states/eV/cell, spin included)
  foo_coop.csv       E, one column per COOP / HP curve + integrated values
  foo_summary.json   Fermi level, average energy, COOP/HP averages, normalisations
  foo.png / foo.pdf  bands | DOS | COOP / -HP plot (unless --no-plot)

Conventions (checked against bind's own printouts, see README):
  * bind writes DOS/COOP as sticks "weight  energy".  They are broadened here
    with normalised Gaussians of width --sigma (eV).
  * DOS: bind's stick weights sum to the number of orbitals per cell; they
    are multiplied by 2 (spin) so that the integral up to E_F = electrons.
  * COOP/HP: the curves are rescaled so that their integral up to E_F equals
    the 'Average Values of COOP's' printed by bind (value per bond, averaged
    over the bonds of the shell), equal to the Mulliken overlap population
    of the bond (checked on diamond, with the bonds written by poscar2bind.py
    >= 29/11/2026; see bind_canonical_bond there).  HP (Hamilton population, eHT
    analogue of COHP) is negative for bonding: plotted as -HP, like -COHP.

Usage
  python bind2csv.py foo.bind              # uses foo.bind.out/.band/.meta.json
  python bind2csv.py foo.bind --sigma 0.1 --emin -25 --emax 5 --fermi-zero
"""
import argparse
import json
import os
import re
import sys

import numpy as np

COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17",
          "#6a4ce2", "#ec4647"]   # fixed categorical order (dataviz reference)


# --------------------------------------------------------------------------
# parsing
# --------------------------------------------------------------------------
def _curve(lines, i):
    """Read '#BEGIN CURVE' ... '#END CURVE' starting after line i.
    Returns (array[[weight, E]], index of the #END line)."""
    data = []
    j = i + 1
    while not lines[j].startswith("#END CURVE"):
        t = lines[j].split(";")[0].split()
        if len(t) >= 2:
            data.append((float(t[0]), float(t[1])))
        j += 1
    return np.array(data).reshape(-1, 2), j


def parse_out(path):
    lines = open(path, errors="replace").read().splitlines()
    res = {"total_dos": None, "pdos": [], "coop": [], "coop_avg": [],
           "fermi": None, "avg_energy": None, "orbital_map": [], "norb": None}
    section = None
    pending_header = []
    i = 0
    while i < len(lines):
        l = lines[i]
        if l.startswith("#Num_Orbitals:"):
            res["norb"] = int(l.split()[1])
        elif l.startswith("; Orbital Mapping"):
            j = i + 1
            while j < len(lines) and re.match(r"^\d+\s", lines[j]):
                res["orbital_map"].append(lines[j].split(None, 1)[1].strip())
                j += 1
            i = j
            continue
        elif l.startswith("### TOTAL DENSITY OF STATES"):
            section = "tdos"
        elif l.startswith("### PROJECTED DENSITY OF STATES"):
            section = "pdos"
            pending_header = []
        elif l.startswith("# COOP (Crystal Orbital"):
            section = "coop"
            pending_header = []
        elif l.startswith("#BEGIN CURVE"):
            data, i = _curve(lines, i)
            if section == "tdos":
                res["total_dos"] = data
            elif section == "pdos":
                res["pdos"].append({"header": " ".join(pending_header), "data": data})
            elif section == "coop":
                res["coop"].append({"header": " ".join(pending_header), "data": data})
            pending_header = []
        elif l.startswith("#Fermi_Energy:"):
            res["fermi"] = float(l.split()[1])
        elif l.startswith("#Average Energy:"):
            res["avg_energy"] = float(l.split()[2])
        elif l.startswith("; Average Values of COOP"):
            j = i + 1
            while j < len(lines) and lines[j].startswith("("):
                res["coop_avg"].append(float(lines[j].split(":")[-1]))
                j += 1
            i = j
            continue
        elif section in ("pdos", "coop") and l.strip():
            pending_header.append(l.strip())
        i += 1
    if res["total_dos"] is None:
        sys.exit(f"no total DOS in {path} (was 'Average Properties' requested?)")
    return res


def parse_band(path):
    lines = open(path).read().splitlines()
    i = next(n for n, l in enumerate(lines) if l.startswith("#BAND_DATA"))
    nums = [l for l in lines[i + 1:i + 6] if not l.startswith(";")]
    nspecial = int(nums[0].split()[0])
    nper = int(nums[1].split()[0])
    norb = int(nums[2].split()[0])
    j = i + 1 + 4  # after the 3 header lines + comment
    while not re.match(r"^\S+\s+[-\d.]+\s+[-\d.]+\s+[-\d.]+\s*$", lines[j]):
        j += 1
    special = []
    for l in lines[j:j + nspecial]:
        t = l.split()
        special.append((t[0], [float(x) for x in t[1:4]]))
    kpts, eig = [], []
    for n, l in enumerate(lines):
        if l.startswith("; K point:"):
            kpts.append([float(x) for x in l.split(":")[1].split()])
            eig.append([float(x) for x in lines[n + 1:n + 1 + norb]])
    return {"special": special, "nper": nper, "norb": norb,
            "k": np.array(kpts), "E": np.array(eig)}


# --------------------------------------------------------------------------
def broaden(sticks, grid, sigma):
    w, e = sticks[:, 0], sticks[:, 1]
    out = np.zeros_like(grid)
    norm = 1.0 / (sigma * np.sqrt(2 * np.pi))
    # chunk to keep memory small for big outputs
    for a in range(0, len(e), 2000):
        d = grid[:, None] - e[None, a:a + 2000]
        out += (np.exp(-0.5 * (d / sigma) ** 2) * w[None, a:a + 2000]).sum(1) * norm
    return out


def integrate_to(sticks, ef):
    return float(sticks[sticks[:, 1] <= ef + 1e-6, 0].sum())


def band_axis(band, meta):
    """Cumulative |dk| (1/A, 2 pi included) along the path; jump segments
    flagged in meta are removed."""
    k = band["k"]
    nseg = len(band["special"]) - 1
    nper = band["nper"]
    rec = np.array(meta["reciprocal_cell_2pi"]) if meta else np.eye(3)
    jumps = set(meta["band"]["jump_segments"]) if meta and meta.get("band") else set()
    if len(k) != nseg * nper + 1:
        print(f"warning: {len(k)} k points, expected {nseg * nper + 1}; "
              "segment bookkeeping disabled", file=sys.stderr)
        jumps, nper = set(), max(1, (len(k) - 1) // max(1, nseg))
    keep = np.ones(len(k), bool)
    x = np.zeros(len(k))
    breaks = []
    for n in range(1, len(k)):
        seg = (n - 1) // nper
        if seg in jumps:
            keep[n] = n == (seg + 1) * nper  # keep only the endpoint of the jump
            x[n] = x[n - 1]
            if n == (seg + 1) * nper:
                breaks.append(n)
        else:
            x[n] = x[n - 1] + np.linalg.norm((k[n] - k[n - 1]) @ rec)
    ticks = []
    for s, (lab, _) in enumerate(band["special"]):
        n = min(s * nper, len(k) - 1)
        lab = "Γ" if lab.upper() in ("G", "GAMMA") else lab
        if ticks and abs(ticks[-1][0] - x[n]) < 1e-9:
            if ticks[-1][1] != lab:
                ticks[-1] = (x[n], ticks[-1][1] + "|" + lab)
        else:
            ticks.append((x[n], lab))
    return x, keep, ticks, breaks


# --------------------------------------------------------------------------
def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("bindfile", help="the bind input file (outputs are <bindfile>.out etc.)")
    p.add_argument("--prefix", help="prefix of the files written (default: bindfile without .bind)")
    p.add_argument("--sigma", type=float, default=0.15, help="Gaussian width, eV")
    p.add_argument("--de", type=float, default=0.01, help="energy step, eV")
    p.add_argument("--emin", type=float, help="plot/grid window (eV, after shift)")
    p.add_argument("--emax", type=float, help="plot/grid window (eV, after shift)")
    p.add_argument("--fermi-zero", action="store_true", help="energies relative to E_F")
    p.add_argument("--no-plot", action="store_true")
    p.add_argument("--formats", default="png,pdf")
    a = p.parse_args(argv)

    base = a.bindfile
    prefix = a.prefix or re.sub(r"\.bind$", "", base)
    meta = None
    if os.path.exists(base + ".meta.json"):
        meta = json.load(open(base + ".meta.json"))
    out = parse_out(base + ".out")
    band = parse_band(base + ".band") if os.path.exists(base + ".band") else None

    ef = out["fermi"]
    shift = ef if (a.fermi_zero and ef is not None) else 0.0
    summary = {"fermi_energy_eV": ef, "average_energy_eV": out["avg_energy"],
               "energy_shift_eV": shift, "sigma_eV": a.sigma, "curves": []}

    # ---- DOS ----------------------------------------------------------------
    tdos = out["total_dos"].copy()
    tdos[:, 0] *= 2.0                          # spin
    allE = tdos[:, 1] - shift
    emin = a.emin if a.emin is not None else allE.min() - 3 * a.sigma
    emax = a.emax if a.emax is not None else allE.max() + 3 * a.sigma
    grid = np.arange(emin, emax + a.de / 2, a.de)
    cols = {"E": grid, "DOS_total": broaden(np.c_[tdos[:, 0], tdos[:, 1] - shift], grid, a.sigma)}
    if ef is not None:
        summary["electrons_from_DOS"] = integrate_to(tdos, ef)
    pdos_labels = [d["label"] for d in meta["pdos"]] if meta else []
    for n, pd in enumerate(out["pdos"]):
        lab = pdos_labels[n] if n < len(pdos_labels) else f"PDOS{n + 1}"
        st = pd["data"].copy()
        st[:, 0] *= 2.0
        cols[f"PDOS_{lab}"] = broaden(np.c_[st[:, 0], st[:, 1] - shift], grid, a.sigma)
        if ef is not None:
            summary["curves"].append({"name": f"PDOS_{lab}", "integral_to_EF": integrate_to(st, ef),
                                      "bind_header": pd["header"]})
    _write_csv(prefix + "_dos.csv", cols)

    # ---- COOP / HP ----------------------------------------------------------
    ccols = {"E": grid}
    coop_meta = meta["coop"] if meta else []
    coop_plot = []
    for n, c in enumerate(out["coop"]):
        cm = coop_meta[n] if n < len(coop_meta) else {}
        is_hp = cm.get("quantity") == "HP" or "H-" in c["header"]
        lab = cm.get("label", f"curve{n + 1}").replace(" ", "_")
        st = c["data"].copy()
        raw_int = integrate_to(st, ef) if ef is not None else None
        avg = out["coop_avg"][n] if n < len(out["coop_avg"]) else None
        scale = (avg / raw_int) if (avg is not None and raw_int not in (None, 0.0)) else 1.0
        st[:, 0] *= scale
        y = broaden(np.c_[st[:, 0], st[:, 1] - shift], grid, a.sigma)
        name = ("mHP_" if is_hp else "COOP_") + lab.split("_", 1)[-1]
        if is_hp:
            y = -y
        ccols[name] = y
        # integrated curve (cumulative, sticks -> exact steps then broadened grid)
        ccols["I" + name] = np.cumsum(y) * a.de
        coop_plot.append((name, is_hp, cm))
        summary["curves"].append({
            "name": name, "bind_average": avg, "raw_stick_integral_to_EF": raw_int,
            "scale_applied": scale, "pair": cm.get("pair"), "d_A": cm.get("d"),
            "nbonds_averaged": cm.get("nbonds"), "bind_header": re.sub(r"^\d+ curves will be generated\.\s*", "", c["header"])})
    if len(ccols) > 1:
        _write_csv(prefix + "_coop.csv", ccols)

    # ---- bands ----------------------------------------------------------------
    if band is not None:
        x, keep, ticks, breaks = band_axis(band, meta)
        E = band["E"] - shift
        bcols = {"x": x[keep], "k1": band["k"][keep, 0], "k2": band["k"][keep, 1],
                 "k3": band["k"][keep, 2]}
        for b in range(E.shape[1]):
            bcols[f"E{b + 1}"] = E[keep, b]
        _write_csv(prefix + "_bands.csv", bcols)
        with open(prefix + "_bands_ticks.csv", "w") as fh:
            fh.write("x,label\n")
            for t in ticks:
                fh.write(f"{t[0]:.6f},{t[1]}\n")

    with open(prefix + "_summary.json", "w") as fh:
        json.dump(summary, fh, indent=1)

    print(f"E_F = {ef} eV ; electrons from DOS = {summary.get('electrons_from_DOS')}")
    for c in summary["curves"]:
        if "bind_average" in c:
            print(f"  {c['name']:28s} average (bind) = {c['bind_average']: .5f}  "
                  f"[{c['nbonds_averaged']} bond(s), d = {c['d_A']} A]")

    if not a.no_plot:
        plot(prefix, a, cols, ccols, coop_plot, band, ef, shift,
             (x, keep, ticks, breaks) if band is not None else None, meta)


def _write_csv(path, cols):
    keys = list(cols)
    arr = np.column_stack([cols[k] for k in keys])
    np.savetxt(path, arr, delimiter=",", header=",".join(keys), comments="", fmt="%.6g")
    print("wrote", path)


def plot(prefix, a, cols, ccols, coop_plot, band, ef, shift, bx, meta):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.edgecolor": "#666666", "axes.labelcolor": "#191919",
                         "xtick.color": "#666666", "ytick.color": "#666666"})
    coops = [c for c in coop_plot if not c[1]]
    hps = [c for c in coop_plot if c[1]]
    widths = ([3] if band is not None else []) + [1.4] + ([1.4] if coops else []) + ([1.4] if hps else [])
    fig, axes = plt.subplots(1, len(widths), sharey=True, figsize=(2.1 * sum(widths) + 1, 5),
                             gridspec_kw={"width_ratios": widths, "wspace": 0.18})
    axes = np.atleast_1d(axes)
    E = cols["E"]
    efs = (ef - shift) if ef is not None else None
    ylab = "E − E$_F$ (eV)" if a.fermi_zero else "E (eV)"
    ia = 0
    if band is not None:
        ax = axes[ia]; ia += 1
        x, keep, ticks, breaks = bx
        Eb = band["E"] - shift
        xs, Es = x[keep], Eb[keep]
        # split lines at path breaks so no line is drawn across a jump
        cut = [int(np.sum(keep[:b])) for b in breaks]
        for part in np.split(np.arange(len(xs)), cut):
            ax.plot(xs[part], Es[part], color="#257de0", lw=1.2)
        for t in ticks:
            ax.axvline(t[0], color="#cccccc", lw=0.8, zorder=0)
        ax.set_xticks([t[0] for t in ticks], [t[1] for t in ticks])
        ax.set_xlim(xs.min(), xs.max())
        ax.set_ylabel(ylab)
        ax.set_title("Bandes", fontsize=10, loc="left")
    # DOS
    ax = axes[ia]; ia += 1
    ax.fill_betweenx(E, 0, cols["DOS_total"], color="#e8e8e8", lw=0)
    ax.plot(cols["DOS_total"], E, color="#191919", lw=1.0, label="totale")
    for n, k in enumerate([k for k in cols if k.startswith("PDOS_")][:len(COLORS)]):
        ax.plot(cols[k], E, color=COLORS[n], lw=1.2, label=k[5:])
    ax.set_xlim(0, None)
    ax.set_xlabel("DOS (états/eV/maille)")
    ax.set_title("DOS", fontsize=10, loc="left")
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    if band is None:
        ax.set_ylabel(ylab)
    # one panel per quantity: COOP is dimensionless, HP is in eV (never one shared axis)
    for group, xlabel in ((coops, "COOP (par liaison)"), (hps, "−HP ≈ −COHP (eV)")):
        if not group:
            continue
        ax = axes[ia]; ia += 1
        ax.axvline(0, color="#999999", lw=0.8)
        for n, (name, is_hp, cm) in enumerate(group[:len(COLORS)]):
            lab = (cm.get("pair") or name) + (f" {cm['d']:.2f} Å" if cm.get("d") else "")
            ax.plot(ccols[name], E, color=COLORS[n], lw=1.2, label=lab)
        ax.set_xlabel(xlabel)
        ax.set_title("← anti-liant | liant →", fontsize=8, loc="center", color="#666666")
        ax.legend(frameon=False, fontsize=7, loc="upper right")
    for ax in axes:
        if efs is not None:
            ax.axhline(efs, color="#ec4647", lw=0.8, ls=":")
    lo = a.emin if a.emin is not None else E.min()
    hi = a.emax if a.emax is not None else E.max()
    axes[0].set_ylim(lo, hi)
    title = meta["formula"] if meta else os.path.basename(prefix)
    fig.suptitle(f"{title} — eHT (YAeHMOP bind), σ = {a.sigma} eV", fontsize=11, x=0.02, ha="left")
    for fmt in a.formats.split(","):
        fig.savefig(f"{prefix}.{fmt}", dpi=200, bbox_inches="tight")
        print("wrote", f"{prefix}.{fmt}")


if __name__ == "__main__":
    main()
