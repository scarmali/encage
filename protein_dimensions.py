import glob
import numpy as np
import pandas as pd
from scipy.spatial import ConvexHull, distance
from Bio.PDB import PDBParser

parser = PDBParser(QUIET=True)

# ---------------------------------------------------------
# Load coordinates
# ---------------------------------------------------------

def load_coordinates(pdb_file):

    structure = parser.get_structure("protein", pdb_file)

    coords = []
    residues = set()
    chains = set()

    for atom in structure.get_atoms():

        if atom.element == "H":
            continue

        coords.append(atom.coord)

        residue = atom.get_parent()
        residues.add((residue.get_parent().id, residue.id))

        chains.add(residue.get_parent().id)

    return (
        np.array(coords),
        len(residues),
        len(chains)
    )

# ---------------------------------------------------------
# Principal dimensions
# ---------------------------------------------------------

def principal_dimensions(coords):

    centroid = coords.mean(axis=0)

    centered = coords - centroid

    cov = np.cov(centered.T)

    eigvals, eigvecs = np.linalg.eigh(cov)

    order = np.argsort(eigvals)[::-1]

    eigvals = eigvals[order]
    eigvecs = eigvecs[:, order]

    rotated = centered @ eigvecs

    mins = rotated.min(axis=0)
    maxs = rotated.max(axis=0)

    dims = np.sort(maxs - mins)[::-1]

    return dims, centered, eigvals

# ---------------------------------------------------------
# Radius of gyration
# ---------------------------------------------------------

def radius_of_gyration(centered):

    return np.sqrt(np.mean(np.sum(centered**2, axis=1)))

# ---------------------------------------------------------
# Maximum dimension
# ---------------------------------------------------------

def maximum_dimension(coords):

    return distance.pdist(coords).max()

# ---------------------------------------------------------
# Convex hull volume
# ---------------------------------------------------------

def convex_hull_volume(coords):

    try:
        return ConvexHull(coords).volume
    except:
        return np.nan

# ---------------------------------------------------------
# Shape descriptors
# ---------------------------------------------------------

def shape_descriptors(eigvals):

    l1, l2, l3 = eigvals

    rg2 = l1 + l2 + l3

    # Asphericity
    b = l1 - 0.5*(l2+l3)

    # Relative shape anisotropy (κ²)
    numerator = (
        (l1-l2)**2 +
        (l2-l3)**2 +
        (l3-l1)**2
    )

    denominator = 2*(rg2**2)

    kappa2 = numerator/denominator

    return b, kappa2

# ---------------------------------------------------------

files = sorted(glob.glob("*.pdb"))

results = []

print("\nAnalysing proteins...\n")

for pdb in files:

    coords, residues, chains = load_coordinates(pdb)

    dims, centered, eigvals = principal_dimensions(coords)

    length, width, thickness = dims

    rg = radius_of_gyration(centered)

    dmax = maximum_dimension(coords)

    volume = convex_hull_volume(coords)

    aspect = length/width

    anisotropy = length/thickness

    asphericity, kappa2 = shape_descriptors(eigvals)

    print(f"{pdb:12s}"
          f"L={length:6.1f}"
          f"W={width:6.1f}"
          f"T={thickness:6.1f}"
          f"Dmax={dmax:6.1f}")

    results.append({

        "Protein": pdb.replace(".pdb","").upper(),

        "Chains": chains,

        "Residues": residues,

        "Length (Å)": round(length,1),

        "Width (Å)": round(width,1),

        "Thickness (Å)": round(thickness,1),

        "Dmax (Å)": round(dmax,1),

        "Radius of gyration (Å)": round(rg,2),

        "Aspect ratio": round(aspect,2),

        "Shape anisotropy": round(anisotropy,2),

        "Asphericity": round(asphericity,3),

        "Relative shape anisotropy": round(kappa2,3),

        "Convex hull volume (Å³)": round(volume)

    })

df = pd.DataFrame(results)

print("\n")
print(df)

df.to_csv("Protein_Structural_Descriptors.csv",index=False)

print("\nSaved Protein_Structural_Descriptors.csv")