from Bio.PDB import PDBParser

file_path = "protein-structure-explorer/data/raw/1crn.pdb"

parser = PDBParser()
structure = parser.get_structure("1crn", file_path)