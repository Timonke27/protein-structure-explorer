#%%
from Bio.PDB import PDBParser

# file path to the PDB file
file_path = "C:/users/timon/Projects/protein-structure-explorer/data/raw/1crn.pdb"

# initialize PDB parser and parse structure from file
parser = PDBParser()
structure = parser.get_structure("1crn", file_path)

# get all models from the structure - 1crn.pdb contains only one model
models = list(structure.get_models())
models

# iterate over models
# PDB hierarchy: Structure > Model > Chain > Residue > Atom
for model in models:
    print(f"Model ID: {model.id}")

    # get all chains from the model
    chains = list(model.get_chains())
    for chain in chains:
        print(f" Chain ID: {chain.id}")

        # get all residues from the chain
        residues = list(chain.get_residues())
        for residue in residues:
            print(f" Residue: {residue.resname} (ID: {residue.id})")

            # get all atoms from the residue
            atoms = list(residue.get_atoms())
            for atom in atoms:
                # print atom details
                print(f"  Atom: {atom.name} (Coordinates: {atom.coord})")

# %%
