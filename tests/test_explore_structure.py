# imports
import os
from Bio.PDB.Structure import Structure
import src.explore_structure as es
import pandas as pd

# test 1: Does load_pdb_structure return a Structure object?
def test_load_pdb_structure():

    """
    Test that a PDB file is loaded correctly and returns a Structure object.
    """

    # Arrange
    file_path = "C:/Users/timon/Projects/protein-structure-explorer/data/raw/1crn.pdb"
    structure_id = "1crn"

    # Act
    structure = es.load_pdb_structure(file_path, structure_id)

    # Assert
    assert isinstance(structure, Structure)
    
# test 2: Does summarize_structure return an object with the correct content?
def test_summarize_structure_content():
    
    """
    Test that a report is generated and contains the correct information.
    """
    
    # Arrange
    file_path = "C:/Users/timon/Projects/protein-structure-explorer/data/raw/1crn.pdb"
    structure_id = "1crn"
    
    structure = es.load_pdb_structure(file_path, structure_id)
    
    # Act
    structure_summary = es.summarize_structure(structure)
    
    # Assert
    assert structure_summary.pdb_id == "1crn"
    assert structure_summary.n_models == 1
    assert structure_summary.n_chains == 1
    assert structure_summary.n_residues == 46
    assert structure_summary.n_atoms == 327
    assert len(structure_summary.aa1_sequence) == structure_summary.n_residues
    
# test 3: Does extract_atom_coordinates return a pandas df with the correct dimensions?
def test_extract_atom_coordinates():
    
    """
    Test that a pandas df is generated and has the correct dimensions (n_atoms, 8).
    """
    
    # Arrange
    file_path = "C:/Users/timon/Projects/protein-structure-explorer/data/raw/1crn.pdb"
    structure_id = "1crn"
    
    structure = es.load_pdb_structure(file_path, structure_id)
    
    # Act
    df = es.extract_atom_coordinates(structure)
    
    # Assert
    assert type(df) == pd.DataFrame
    assert df.shape[0] == len(list(structure.get_atoms()))
    assert df.shape[1] == 8
    
# test 4: Does generate_report return a txt file at the correct location?
def test_generate_report_location():

    """
    Test that a report is generated and saved to the correct location.
    """

    # Arrange
    file_path = "C:/Users/timon/Projects/protein-structure-explorer/data/raw/1crn.pdb"
    output_path = "C:/Users/timon/Projects/protein-structure-explorer/output/1crn_structure_summary.txt"
    structure_id = "1crn"
    
    structure = es.load_pdb_structure(file_path, structure_id)
    structure_summary = es.summarize_structure(structure)

    # Act
    es.generate_report(structure_summary)

    # Assert
    assert os.path.exists(output_path)
    
