from Bio.PDB import PDBParser

# file path to the PDB file
file_path = "C:/users/timon/Projects/protein-structure-explorer/data/raw/1crn.pdb"

# initialize PDB parser and parse structure from file
parser = PDBParser()
structure = parser.get_structure("1crn", file_path)

# # get all models from the structure - 1crn.pdb contains only one model
# models = list(structure.get_models())
# models

# # iterate over models
# # PDB hierarchy: Structure > Model > Chain > Residue > Atom
# for model in models:
#     print(f"Model ID: {model.id}")

#     # get all chains from the model
#     chains = list(model.get_chains())
#     for chain in chains:
#         print(f" Chain ID: {chain.id}")

#         # get all residues from the chain
#         residues = list(chain.get_residues())
#         for residue in residues:
#             print(f" Residue: {residue.resname} (ID: {residue.id})")

#             # get all atoms from the residue
#             atoms = list(residue.get_atoms())
#             for atom in atoms:
#                 # print atom details
#                 print(f"  Atom: {atom.name} (Coordinates: {atom.coord})")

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

    # create 3 letter AA sequence from residues
    aa3_sequence = []
    for residue in residues:
        aa3_sequence.append(residue.resname)
        
    # create 1 letter code sequence from residues
    AA3_to_AA1 = {
        'ALA': 'A', 'CYS': 'C', 'ASP': 'D', 'GLU': 'E', 'PHE': 'F',
        'GLY': 'G', 'HIS': 'H', 'ILE': 'I', 'LYS': 'K', 'LEU': 'L',
        'MET': 'M', 'ASN': 'N', 'PRO': 'P', 'GLN': 'Q', 'ARG': 'R',
        'SER': 'S', 'THR': 'T', 'VAL': 'V', 'TRP': 'W', 'TYR': 'Y'
    }
    
    aa1_sequence = "".join(AA3_to_AA1[aa] for aa in aa3_sequence)
    
    # get all unique chain ids from chains
    chain_ids = list(set(chain.id for chain in chains))
    
    # get residue composition
    residue_composition = {}
    
    for aa in aa3_sequence:
        if aa in residue_composition:
            residue_composition[aa] += 1
        else:
            residue_composition[aa] = 1

    # create a summary dictionary
    structure_summary = {
        "pdb_id": structure.id,
        "n_models": n_models,
        "n_chains": n_chains,
        "chain_ids": chain_ids,
        "n_residues": n_residues,
        "aa3_sequence": aa3_sequence,
        "aa1_sequence": aa1_sequence,
        "residue_composition": residue_composition,
        "n_atoms": n_atoms, 
    }
    
    return structure_summary
    
structure_summary = summarize_structure(structure)