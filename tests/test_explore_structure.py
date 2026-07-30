# imports
from Bio.PDB.Structure import Structure
from src.explore_structure import load_pdb_structure

# test 1: Does load_pdb_structure return a Structure object?
def test_load_pdb_structure():

    """
    Test that a PDB file is loaded correctly and returns a Structure object.
    """

    # Arrange
    file_path = "C:/Users/timon/Projects/protein-structure-explorer/data/raw/1crn.pdb"
    structure_id = "1crn"

    # Act
    structure = load_pdb_structure(file_path, structure_id)

    # Assert
    assert isinstance(structure, Structure)
