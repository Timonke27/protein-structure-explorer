# imports
import os
from Bio.PDB.Structure import Structure
import src.explore_structure as es
import pandas as pd
import numpy as np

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
    atom_df = es.extract_atom_coordinates(structure)
    
    # Assert
    assert type(atom_df) == pd.DataFrame
    assert atom_df.shape[0] == len(list(structure.get_atoms()))
    assert atom_df.shape[1] == 8
    
def test_generate_report_location():

    """
    Test that generate_report creates a report file in the output directory.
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
    
def test_get_ca_coordinates():

    """
    Test that get_ca_coordinates returns a pandas df with the correct dimensions (n_CA_atoms, 9).
    """

    # Arrange
    file_path = "C:/Users/timon/Projects/protein-structure-explorer/data/raw/1crn.pdb"
    structure_id = "1crn"
    
    structure = es.load_pdb_structure(file_path, structure_id)
    atom_df = es.extract_atom_coordinates(structure)

    # Act
    ca_df = es.get_ca_coordinates(atom_df)

    # Assert
    assert type(ca_df) == pd.DataFrame
    assert ca_df.shape[0] == len(atom_df[atom_df.atom_name == "CA"])
    assert ca_df.shape[1] == 9

def test_calculate_distance_matrix():

    """
    Test that calculate_distance_matrix returns a numpy array with the correct dimensions (n_CA_atoms, n_CA_atoms).
    """

    # Arrange
    file_path = "C:/Users/timon/Projects/protein-structure-explorer/data/raw/1crn.pdb"
    structure_id = "1crn"
    
    structure = es.load_pdb_structure(file_path, structure_id)
    atom_df = es.extract_atom_coordinates(structure)
    ca_df = es.get_ca_coordinates(atom_df)

    # Act
    distance_matrix = es.calculate_distance_matrix(ca_df)

    # Assert
    assert type(distance_matrix) == np.ndarray
    assert distance_matrix.shape[0] == len(ca_df)
    assert distance_matrix.shape[1] == len(ca_df)