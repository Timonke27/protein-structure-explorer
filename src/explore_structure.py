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
def load_pdb_structure(file_path = str, id = str):
    """
    Load a PDB structure from a file and return the structure object
    
    Parameters:
    file_path (str): The path to the PDB file.
    id (str): The ID for the structure.
    
    Returns:
    structure (Bio.PDB.PDBParser.PDBParser.get_structure): The parsed PDB structure object.
    """
    parser = PDBParser()
    structure = parser.get_structure(id, file_path)

    return structure
# %%
def summarize_structure(structure):
    """
    Summarize the structure by returning a list with the number of models, chains, residues and atoms

    Parameters: 
    structure (Bio.PDB.PDBParser.PDBParser.get_structure): The parsed PDB structure object.
    
    Returns:
    structure_summary (dict): A dictionary containing the number of models, chains, residues and atoms.
    """

    # get all models from the structure
    models = list(structure.get_models())
    n_models = len(models)

    # get all chains from the structure
    chains = list(structure.get_chains())
    n_chains = len(chains)

    # get all residues from the structure
    residues = list(structure.get_residues())
    n_residues = len(residues)

    # get all atoms from the structure
    atoms = list(structure.get_atoms())
    n_atoms = len(atoms)

    # create AA sequence from residues
    

    # create a summary dictionary
    structure_summary = {
        "pdb_id": structure.id,
        "n_models": n_models,
        "n_chains": n_chains,
        "n_residues": n_residues,
        "n_atoms": n_atoms
    }
    