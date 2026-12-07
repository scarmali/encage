"""
ferritin_regime_predictor.py

Descriptor-guided prediction of the likely ferritin encapsulation regime for a
protein cargo, from its PDB structure. Extends protein_dimensions.py by adding:

    (1) net charge at pH 7.4  (electrostatic descriptor)
    (2) solvent-excluded (SES) molecular volume + cavity volume ratio (steric descriptor)
    (3) a hierarchical outcome decision, matching the framework:
          electrostatics  ->  sterics  ->  structural organisation

Outcomes
--------
    Regime I    efficient luminal encapsulation
    Regime II   accommodation possible - structural-organisation dependent
    Regime III  charge-driven off-pathway assembly
    NE          predicted: no encapsulation - oversized AND single-domain/rigid

Regimes I-III were each characterised experimentally. "NE" is NOT a fourth regime:
it falls outside all three, follows from the logic of the framework rather than from
data (the calibration panel contained no oversized rigid single-domain cargo), and
remains to be tested. It is therefore reported without a numeral.

This decision logic is kept in lockstep with webapp/encage_core.py, which is the
version the enCAGE web app runs; the two must agree branch for branch.

Structural organisation (the `multidomain` flag)
------------------------------------------------
Conformational flexibility cannot be judged from a single static structure, so it is
user-supplied rather than inferred. It is consulted ONLY for oversized cargo that has
already passed the electrostatic check:
    yes -> Regime II        no -> NE        unspecified -> reported as unresolved
Set it per protein via the `multidomain` column in --overrides, or globally with
--multidomain yes|no. Left unset, oversized cargo is flagged unresolved rather than
being silently assigned to Regime II.

Calibration note
----------------
Regime boundaries are calibrated on a small in-house cargo panel (equine apoferritin,
pH cycling). This tool is a heuristic DESIGN AID / hypothesis generator, not a validated
classifier. Thresholds are exposed in CONFIG and should be refined as more data accrue.

Consistency with the manuscript
-------------------------------
* Net charge in the paper is from Prot pi; the built-in Henderson-Hasselbalch value is an
  ESTIMATE (typically within ~1-1.5 units). For the definitive call, supply Prot pi values
  via --overrides (see below).
* Volume ratio in the paper uses ChimeraX solvent-excluded volume / 268 nm^3. This tool
  will call ChimeraX headless if available; otherwise it falls back to an approximate
  grid volume (flagged) or uses an override.

Overrides file (recommended for manuscript-consistent calls)
------------------------------------------------------------
CSV named e.g. overrides.csv with any of these columns (match on 'protein' = PDB stem, case-insensitive):
    protein,net_charge,ses_volume_A3,multidomain,chains
Values given here are used verbatim (labelled 'provided'); missing values are computed.
`multidomain` accepts yes/no (or true/false, 1/0); blank leaves it unspecified.
`chains` accepts 'A' or 'A,B,C'; blank analyses every chain in the file (see below). The
.pdb files shipped in this repo are already trimmed to one functional protein, so the
column is left blank in overrides_example.csv - it matters for files fetched from RCSB.

What counts as "the protein"
----------------------------
Crystallographic waters, ions and bound ligands are excluded from both the geometry and
the net charge, as in the manuscript's methods. HETATM records that are covalently part
of the chain are kept: selenomethionine and the like contribute normally, and GFP-type
chromophores (formed by cyclisation of the protein's own residues) count towards the
geometry while contributing no standard ionisable groups. One rule, `is_protein_residue`,
governs both descriptors so they can never disagree.

Choosing chains
---------------
A PDB entry often holds several copies of the same molecule in the asymmetric unit, and
descriptors computed over all of them describe the crystal packing rather than the cargo.
The manuscript retained "all chains corresponding to a single functional protein", so pass
--chains (or the per-protein `chains` column) to match it. On files downloaded straight
from RCSB it makes a large difference:

    1AO6 (HSA)  all chains (A+B)        Dmax 11.81 nm      chains A      Dmax 9.27 nm  (paper 9.3)
    4CHA (CT)   all chains (2 copies)   Dmax  7.29 nm      chains A,B,C  Dmax 5.26 nm  (paper 5.3)

Note that ChimeraX is handed the whole file and cannot be given a chain subset, so when
--chains is in use the volume falls back to the grid estimate (clearly labelled) rather
than silently mixing a whole-file volume with chain-restricted geometry. Supply a
ChimeraX volume for the selection via --overrides for a manuscript-consistent ratio.

Usage
-----
    python ferritin_regime_predictor.py                 # all *.pdb in cwd
    python ferritin_regime_predictor.py --overrides overrides.csv
    python ferritin_regime_predictor.py --cationic-threshold 5 --pH 7.4
    python ferritin_regime_predictor.py --multidomain no # treat unlisted cargo as rigid
"""

import argparse, glob, os, re, shutil, subprocess, sys, tempfile
import numpy as np
import pandas as pd
from scipy.spatial import ConvexHull, distance, cKDTree
from Bio.PDB import PDBParser

parser = PDBParser(QUIET=True)

# --------------------------------------------------------------------------- #
# CONFIG  (thresholds encode the framework; adjust as data accrue)
# --------------------------------------------------------------------------- #
CAVITY_VOLUME_NM3 = 268.0     # equine apoferritin lumen (Table 1)
CAVITY_DMAX_NM    = 8.0       # nominal cavity diameter
DEFAULTS = dict(
    cationic_threshold = 5.0,   # net charge >= this -> Regime III (off-pathway)
    cationic_warn_low  = 3.0,   # cautionary cationic band lower edge
    high_occupancy     = 0.5,   # volume ratio above which Regime I loading may drop
    pH                 = 7.4,
)

# EMBOSS pKa set (used for the built-in net-charge ESTIMATE)
PKA = dict(Nt=8.6, Ct=3.6, K=10.8, R=12.5, H=6.5, D=3.9, E=4.1, C=8.5, Y=10.1)

THREE2ONE = {
 'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G',
 'HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S',
 'THR':'T','TRP':'W','TYR':'Y','VAL':'V',
 # common modified / chromophore residues -> nearest standard (charge-neutral handling)
 'MSE':'M','SEC':'C','PYL':'K','CRO':'', 'CR2':'', 'CRQ':'', 'NRQ':'',
}

def is_protein_residue(res):
    """True for residues belonging to the polypeptide; False for waters, ions
    and bound ligands.

    The manuscript removed crystallographic water molecules, ions and bound
    ligands before analysis, so they must not contribute to the geometry.
    Standard residues carry a blank hetero flag. Residues that are covalently
    part of the chain but stored as HETATM - selenomethionine and the like, and
    the GFP-type chromophores formed by cyclisation of the protein's own
    residues - are protein, and are kept by matching their name in THREE2ONE.

    Used for BOTH the geometry and the sequence, so the two can never disagree
    about what counts as the protein. Kept in lockstep with
    webapp/encage_core.is_protein_residue.
    """
    if res.id[0] == " ":
        return True
    return res.resname.strip() in THREE2ONE


# --------------------------------------------------------------------------- #
# Geometry (from protein_dimensions.py)
# --------------------------------------------------------------------------- #
def load_structure(pdb_file, chains=None):
    """Parse a PDB file into heavy-atom coordinates.

    chains: optional iterable of chain IDs to restrict to (default: all chains).
    A PDB entry often holds several copies of the same molecule in the
    asymmetric unit, and descriptors computed over all of them describe the
    crystal packing rather than the cargo - the manuscript retained the chains
    making up a single functional protein. See --chains.
    """
    structure = parser.get_structure("protein", pdb_file)
    chain_set = set(chains) if chains is not None else None
    coords, elements = [], []
    for atom in structure.get_atoms():
        if atom.element == "H":
            continue
        residue = atom.get_parent()
        if not is_protein_residue(residue):     # waters, ions, bound ligands
            continue
        if chain_set is not None and residue.get_parent().id not in chain_set:
            continue
        coords.append(atom.coord)
        elements.append(atom.element)
    if len(coords) < 10:
        raise SystemExit(
            f"[error] {os.path.basename(pdb_file)}: fewer than 10 heavy atoms were parsed"
            + (f" from chain(s) {','.join(sorted(chain_set))}." if chain_set else ".")
            + " Check the file, or the chain IDs given."
        )
    return structure, np.array(coords), elements

def principal_dimensions(coords):
    centroid = coords.mean(axis=0)
    centered = coords - centroid
    cov = np.cov(centered.T)
    eigvals, eigvecs = np.linalg.eigh(cov)
    order = np.argsort(eigvals)[::-1]
    eigvals = eigvals[order]; eigvecs = eigvecs[:, order]
    rotated = centered @ eigvecs
    dims = np.sort(rotated.max(axis=0) - rotated.min(axis=0))[::-1]
    return dims, centered, eigvals

def radius_of_gyration(centered):
    return np.sqrt(np.mean(np.sum(centered**2, axis=1)))

def maximum_dimension(coords):
    return distance.pdist(coords).max()

def relative_shape_anisotropy(eigvals):
    l1,l2,l3 = eigvals
    rg2 = l1+l2+l3
    num = (l1-l2)**2 + (l2-l3)**2 + (l3-l1)**2
    return num/(2*rg2**2)

# --------------------------------------------------------------------------- #
# Electrostatics
# --------------------------------------------------------------------------- #
def sequence_from_structure(structure, chains=None):
    """Single-letter sequence of the residues in `structure`.

    chains: optional iterable of chain IDs, matching load_structure. It must be
    applied here too - otherwise a chain-restricted run would take its geometry
    from the selected chains but its net charge from the whole file, which for a
    crystallographic multimer means a charge several times too large.
    """
    seq, unknown = [], []
    chain_set = set(chains) if chains is not None else None
    for res in structure.get_residues():
        if chain_set is not None and res.get_parent().id not in chain_set:
            continue
        if not is_protein_residue(res):
            # Waters, ions and bound ligands are removed before analysis, so
            # they are not "unknown residues" - don't report them as such.
            continue
        name = res.resname.strip()
        aa = THREE2ONE.get(name)
        if aa is None:              # a standard-flagged residue we don't know
            unknown.append(name)
        elif aa != "":
            seq.append(aa)
        # aa == "": part of the chain (e.g. a GFP chromophore) but contributes
        # no standard ionisable groups, so it is counted as protein and skipped.
    return "".join(seq), sorted(set(unknown))

def chain_sequences(structure):
    """{chain id: single-letter sequence}, protein residues only.

    Kept in lockstep with encage_core.chain_sequences.
    """
    out = {}
    for chain in structure.get_chains():
        seq = []
        for res in chain:
            if not is_protein_residue(res):
                continue
            aa = THREE2ONE.get(res.resname.strip())
            if aa:
                seq.append(aa)
        if seq:
            out[chain.id] = "".join(seq)
    return out


def unselected_chain_note(structure, chains):
    """Warn when a whole multi-chain file was analysed without --chains.

    Kept in lockstep with encage_core.unselected_chain_note: deposited
    asymmetric units often hold several copies of the cargo, and measuring
    across all of them inflates Dmax and net charge while still looking
    plausible. Returns None when there is nothing to warn about.
    """
    if chains:
        return None
    seqs = chain_sequences(structure)
    if len(seqs) < 2:
        return None

    ids = sorted(seqs)
    groups = {}
    for cid in ids:
        groups.setdefault(seqs[cid], []).append(cid)
    repeated = sorted((g for g in groups.values() if len(g) > 1), key=lambda g: g[0])

    msg = ("no --chains given, so all %d chains were analysed together (%s)"
           % (len(ids), ", ".join(ids)))
    if repeated:
        msg += ("; chains %s have identical sequences, so this file appears to hold "
                "more than one copy of the same protein - Dmax and net charge are "
                "measured across every copy and will be too large"
                % "; ".join("/".join(g) for g in repeated))
    else:
        msg += ("; if these are separate copies rather than one functional protein, "
                "name the chains of a single copy")
    return msg


def net_charge(seq, pH, n_termini=1):
    if not seq:
        return float("nan")
    q = 0.0
    q += n_termini * 1/(1+10**(pH-PKA['Nt']))
    q -= n_termini * 1/(1+10**(PKA['Ct']-pH))
    for aa in ('K','R','H'):
        q += seq.count(aa)/(1+10**(pH-PKA[aa]))
    for aa in ('D','E','C','Y'):
        q -= seq.count(aa)/(1+10**(PKA[aa]-pH))
    return q

# --------------------------------------------------------------------------- #
# Volume: ChimeraX SES (preferred) -> grid fallback
# --------------------------------------------------------------------------- #
def find_chimerax():
    for name in ("chimerax","ChimeraX"):
        p = shutil.which(name)
        if p: return p
    for pat in ("/Applications/ChimeraX*.app/Contents/bin/ChimeraX",
                "/usr/lib/ucsf-chimerax/bin/ChimeraX",
                "/opt/UCSF/ChimeraX*/bin/ChimeraX"):
        hits = glob.glob(pat)
        if hits: return sorted(hits)[-1]
    return None

def ses_volume_chimerax(pdb_file, exe):
    """Return solvent-excluded volume in A^3 from ChimeraX (or None).
    Runs ChimeraX in the file's directory and opens by basename to avoid any
    path-quoting problems (e.g. apostrophes/spaces in the directory path).
    Builds the molecular (SES) surface (#1.1) and parses the enclosed-volume line."""
    absdir = os.path.dirname(os.path.abspath(pdb_file)) or "."
    base = os.path.basename(pdb_file)
    cmd_script = "open %s; surface; measure volume #1.1; exit" % base
    for flags in (["--nogui"], ["--nogui", "--offscreen"]):
        try:
            out = subprocess.run([exe] + flags + ["--cmd", cmd_script],
                                 capture_output=True, text=True, timeout=300, cwd=absdir)
            text = out.stdout + out.stderr
            m = re.findall(r"[Ee]nclosed volume[^=]*=\s*([-+0-9.eE]+)", text)
            if m:
                return float(m[-1])
        except Exception:
            continue
    return None

ATOM_RADII = {"C":1.70,"N":1.55,"O":1.52,"S":1.80,"P":1.80,"SE":1.90,"FE":1.80,
              "ZN":1.39,"MG":1.73,"CA":1.90,"NA":1.90,"K":2.75,"CL":1.75}
def grid_vdw_volume(coords, elements, spacing=0.6):
    """Approximate molecular (van der Waals union) volume in A^3. Underestimates SES."""
    radii = np.array([ATOM_RADII.get(e.upper(),1.70) for e in elements])
    lo = coords.min(0) - radii.max() - spacing
    hi = coords.max(0) + radii.max() + spacing
    gx = np.arange(lo[0],hi[0],spacing); gy = np.arange(lo[1],hi[1],spacing); gz = np.arange(lo[2],hi[2],spacing)
    tree = cKDTree(coords)
    occ = 0
    # process a plane at a time to bound memory
    XY = np.array(np.meshgrid(gx, gy, indexing="ij")).reshape(2,-1).T
    for z in gz:
        pts = np.column_stack([XY, np.full(len(XY), z)])
        d, idx = tree.query(pts, k=1)
        occ += np.count_nonzero(d <= radii[idx])
    return occ * spacing**3

# --------------------------------------------------------------------------- #
# Regime decision
# --------------------------------------------------------------------------- #
def classify_regime(q, dmax_nm, vol_ratio, cfg, multidomain=None):
    """Electrostatics -> sterics -> structural-organisation regime call.

    Kept deliberately in lockstep with webapp/encage_core.classify_regime: same
    thresholds, same branch order, same outcomes.

    multidomain: only consulted for oversized cargo (Dmax > cavity) that has
    already passed the electrostatic check. None means "not yet resolved" and
    is reported as such rather than silently treated as Regime II.
        True  -> Regime II (accommodation)
        False -> "NE" / predicted: no encapsulation (oversized + single-domain/rigid)
        None  -> unresolved; supply multidomain=True/False to resolve

    Note on "NE": predicted non-encapsulation is deliberately NOT numbered as a
    fourth regime. Regimes I-III are experimentally characterised; the oversized
    single-domain/rigid branch falls outside all three and is a prediction of the
    framework that remains to be tested (no such cargo was in the calibration
    panel).
    """
    notes = []
    if not np.isnan(q) and q >= cfg["cationic_threshold"]:
        notes.append("strongly cationic surface favours charge-driven off-pathway assembly")
        if q < cfg["cationic_threshold"] + 1.5:
            notes.append("net charge sits close to the Regime III threshold - call is tentative")
        return "III (charge-driven off-pathway)", notes
    if not np.isnan(q) and q >= cfg["cationic_warn_low"]:
        notes.append("net charge in the cautionary cationic band (%.0f to %.0f) - Regime III not excluded"
                     % (cfg["cationic_warn_low"], cfg["cationic_threshold"]))
    if dmax_nm <= CAVITY_DMAX_NM:
        if not np.isnan(vol_ratio) and vol_ratio > cfg["high_occupancy"]:
            notes.append("high cavity occupancy (vol ratio %.2f) - loading efficiency may be reduced" % vol_ratio)
        return "I (efficient luminal encapsulation)", notes
    notes.append("Dmax exceeds the ~8 nm cavity: encapsulation depends on multidomain flexibility / "
                 "adaptive packing, which cannot be judged from a single static structure")
    if multidomain is True:
        return "II (accommodation possible - structural-organisation dependent)", notes
    if multidomain is False:
        notes.append("oversized cargo with single-domain/rigid architecture: adaptive packing is not "
                     "expected, so encapsulation is not predicted")
        notes.append("this outcome falls outside Regimes I-III. It is a prediction of the framework "
                     "rather than an experimentally characterised regime, and remains to be tested")
        return "NE (predicted: no encapsulation)", notes
    notes.append("oversized cargo; set multidomain to resolve - Regime II if multidomain/flexible, "
                 "predicted non-encapsulation if single-domain rigid")
    return "II/NE (unresolved)", notes


def parse_chains(value):
    """Coerce a CSV cell / CLI string to a list of chain IDs, or None.

    'A' -> ['A'];  'A,B,C' or 'A B C' -> ['A','B','C'];  blank/NaN -> None,
    meaning every chain in the file."""
    if value is None:
        return None
    if isinstance(value, float) and value != value:     # NaN
        return None
    ids = [c.strip() for c in re.split(r"[,\s]+", str(value)) if c.strip()]
    return ids or None


def parse_multidomain(value):
    """Coerce a CSV cell / CLI string to True / False / None (unspecified)."""
    if value is None:
        return None
    if isinstance(value, bool):
        return value
    if isinstance(value, (int, float)):
        if value != value:          # NaN
            return None
        return bool(value)
    s = str(value).strip().lower()
    if s in ("true", "yes", "y", "1", "multidomain", "flexible"):
        return True
    if s in ("false", "no", "n", "0", "single", "single-domain", "rigid"):
        return False
    return None

# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(description="Predict ferritin encapsulation regime from PDB structure.")
    ap.add_argument("--glob", default="*.pdb")
    ap.add_argument("--overrides", default=None,
                    help="CSV with columns protein,net_charge,ses_volume_A3,multidomain")
    ap.add_argument("--pH", type=float, default=DEFAULTS["pH"])
    ap.add_argument("--cationic-threshold", type=float, default=DEFAULTS["cationic_threshold"])
    ap.add_argument("--chains", default=None,
                    help="chain IDs making up ONE functional protein, e.g. 'A' or 'A,B,C'. "
                         "Applied to every input file; use the 'chains' column in --overrides "
                         "to set it per protein. Omit to analyse every chain in the file.")
    ap.add_argument("--multidomain", choices=["yes", "no"], default=None,
                    help="default architecture for cargo not listed in --overrides; only consulted "
                         "for oversized cargo. Omit to leave oversized calls unresolved.")
    ap.add_argument("--no-chimerax", action="store_true", help="skip ChimeraX, use grid-volume estimate")
    ap.add_argument("--chimerax", default=None, help="explicit path to the ChimeraX executable")
    args = ap.parse_args()

    cfg = dict(DEFAULTS); cfg["cationic_threshold"] = args.cationic_threshold
    md_default = parse_multidomain(args.multidomain)
    chains_default = parse_chains(args.chains)

    overrides = {}
    if args.overrides and os.path.exists(args.overrides):
        od = pd.read_csv(args.overrides)
        od.columns = [c.strip().lower() for c in od.columns]
        for _,r in od.iterrows():
            overrides[str(r["protein"]).lower()] = r

    exe = None if args.no_chimerax else (args.chimerax if args.chimerax and os.path.exists(args.chimerax) else find_chimerax())
    if not args.no_chimerax and exe is None:
        print("[warn] ChimeraX not found on PATH - volume will use an APPROXIMATE grid estimate "
              "(or overrides). For manuscript-consistent volume ratios, supply ChimeraX volumes via --overrides.")

    files = sorted(glob.glob(args.glob))
    if not files:
        print("No PDB files match", args.glob); return

    rows = []
    print("\n=== Ferritin encapsulation regime prediction ===")
    print("(heuristic design aid; boundaries calibrated on equine apoferritin, pH cycling)\n")
    for pdb in files:
        stem = os.path.basename(pdb).replace(".pdb","")
        ov = overrides.get(stem.lower(), {})

        # chain selection: per-protein override wins, else the CLI default.
        chains = chains_default
        if "chains" in ov and pd.notna(ov.get("chains")):
            chains = parse_chains(ov["chains"])

        structure, coords, elements = load_structure(pdb, chains=chains)
        dims, centered, eigvals = principal_dimensions(coords)
        L,W,T = dims
        dmax_A = maximum_dimension(coords); dmax_nm = dmax_A/10.0
        kappa2 = relative_shape_anisotropy(eigvals)

        # charge
        if "net_charge" in ov and pd.notna(ov.get("net_charge")):
            q = float(ov["net_charge"]); q_src = "provided"
        else:
            seq, unknown = sequence_from_structure(structure, chains=chains)
            q = net_charge(seq, args.pH); q_src = "estimated (HH)"
            if unknown:
                print(f"[note] {stem}: non-standard residues ignored in charge: {unknown}")

        # volume
        if "ses_volume_a3" in ov and pd.notna(ov.get("ses_volume_a3")):
            vol_A3 = float(ov["ses_volume_a3"]); v_src = "provided"
        elif exe and chains:
            # ChimeraX is handed the whole file, so its SES volume would cover
            # every chain while the other descriptors cover the selection. Use
            # the grid estimate, which honours the selection, instead.
            vol_A3 = grid_vdw_volume(coords, elements); v_src = "grid VdW (approx; chain subset)"
        elif exe:
            vol_A3 = ses_volume_chimerax(pdb, exe); v_src = "ChimeraX SES"
            if vol_A3 is None:
                vol_A3 = grid_vdw_volume(coords, elements); v_src = "grid VdW (approx)"
        else:
            vol_A3 = grid_vdw_volume(coords, elements); v_src = "grid VdW (approx)"

        vol_nm3 = vol_A3/1000.0 if vol_A3==vol_A3 else float("nan")
        vol_ratio = vol_nm3/CAVITY_VOLUME_NM3 if vol_nm3==vol_nm3 else float("nan")

        # structural organisation: per-protein override wins, else the CLI default.
        # Consulted only for oversized cargo, so it is harmless when absent.
        md = md_default
        if "multidomain" in ov and pd.notna(ov.get("multidomain")):
            md = parse_multidomain(ov["multidomain"])
        md_src = "provided" if md is not None else "not specified"

        regime, notes = classify_regime(q, dmax_nm, vol_ratio, cfg, multidomain=md)

        # First: if the wrong thing was measured, that outranks the regime call.
        chain_note = unselected_chain_note(structure, chains)
        if chain_note:
            notes.insert(0, chain_note)

        print(f"- {stem}" + (f"  [chains {','.join(chains)}]" if chains else ""))
        print(f"    Dmax = {dmax_nm:.2f} nm | vol ratio = {vol_ratio:.3f} ({v_src}) | "
              f"net charge = {q:+.1f} ({q_src})")
        if dmax_nm > CAVITY_DMAX_NM:
            print(f"    multidomain / flexible = "
                  f"{'yes' if md is True else 'no' if md is False else '?'} ({md_src})")
        print(f"    -> Predicted outcome: {regime}")
        for n in notes:
            print(f"       * {n}")
        print()

        rows.append(dict(Protein=stem.upper(),
                         **{"Length (nm)":round(L/10,2),"Width (nm)":round(W/10,2),"Thickness (nm)":round(T/10,2),
                            "Dmax (nm)":round(dmax_nm,2),
                            "SES volume (nm^3)":round(vol_nm3,2) if vol_nm3==vol_nm3 else np.nan,
                            "Volume ratio":round(vol_ratio,3) if vol_ratio==vol_ratio else np.nan,
                            "Volume source":v_src,
                            "Net charge (pH %.1f)"%args.pH:round(q,1) if q==q else np.nan,
                            "Charge source":q_src,
                            "Rel. shape anisotropy":round(kappa2,3),
                            "Chains":",".join(chains) if chains else "all",
                            "Multidomain / flexible":("yes" if md is True else
                                                      "no" if md is False else "not specified"),
                            "Predicted outcome":regime,
                            "Notes":"; ".join(notes)}))

    df = pd.DataFrame(rows)
    out = "Ferritin_regime_predictions.csv"
    df.to_csv(out, index=False)
    print("Saved", out)

if __name__ == "__main__":
    main()
