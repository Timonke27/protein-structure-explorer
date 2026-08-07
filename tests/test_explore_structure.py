# imports
import os
from Bio.PDB.Structure import Structure
import src.explore_structure as es
import pandas as pd
import numpy as np

def test_load_pdb_structure():

    """
    Test that a PDB file is loaded correctly and returns a Structure object.
    """

    # Arrange
    file_path = "C:/Users/timon/Projects/protein-structure-explorer/data/pdb/1crn.pdb"
    structure_id = "1crn"

    # Act
    structure = es.load_pdb_structure(file_path, structure_id)

    # Assert
    assert isinstance(structure, Structure)
    
def test_summarize_structure_content():
    
    """
    Test that a report is generated and contains the correct information.
    """
    
    # Arrange
    file_path = "C:/Users/timon/Projects/protein-structure-explorer/data/pdb/1crn.pdb"
    structure_id = "1crn"
    
    structure = es.load_pdb_structure(file_path, structure_id)
    
    # Act
    structure_summary = es.summarize_structure(structure)
    
    # Assert
    assert structure_summary.pdb_id == "1crn"
    assert structure_summary.n_models == 1
    assert structure_summary.n_chains == 1
    assert structure_summary.n_total_residues == 46
    assert structure_summary.n_atoms == 327
  
def test_extract_atom_coordinates():
    
    """
    Test that a pandas df is generated and has the correct dimensions (n_atoms, 8).
    """
    
    # Arrange
    file_path = "C:/Users/timon/Projects/protein-structure-explorer/data/pdb/1crn.pdb"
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
    file_path = "C:/Users/timon/Projects/protein-structure-explorer/data/pdb/1crn.pdb"
    output_path = "C:/Users/timon/Projects/protein-structure-explorer/output/reports/1crn_structure_summary.txt"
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
    file_path = "C:/Users/timon/Projects/protein-structure-explorer/data/pdb/1crn.pdb"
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
    file_path = "C:/Users/timon/Projects/protein-structure-explorer/data/pdb/1crn.pdb"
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

def test_find_contacts():
    
    """
    Test that find_contacts correctly identifies contacts.
    """
    
    # Arrange
    distance_matrix = np.array([
        [0, 5, 10],
        [5, 0, 7], 
        [10, 7, 0]
        ])
    
    # Act 
    contacts = es.find_contacts(distance_matrix, threshold = 8.0)
    
    # Assert
    assert isinstance(contacts, np.ndarray) # Check that the contacts array is a numpy array
    assert contacts.shape == distance_matrix.shape # Check that the contacts array has the same shape as the distance matrix
    assert contacts.dtype == bool # Check that the contacts array is of boolean type
    assert contacts[0, 1] == True # Check that the contact is correctly identified as True
    assert contacts[1, 2] == True # Check that the contact is correctly identified as True
    assert contacts[0, 2] == False # Check that the contact is correctly identified as False
    assert np.all(contacts == contacts.T)  # Check symmetry
    assert np.all(np.diag(contacts) == False)  # Check diagonal is False

def test_plot_contact_map():

    """
    Test that plot_contact_map generates a plot and saves it as a PNG file.
    """
    
    # Arrange
    distance_matrix = np.array([
        [0, 5, 10],
        [5, 0, 7], 
        [10, 7, 0]
        ])
    
    contacts = es.find_contacts(distance_matrix, threshold = 8.0)
    output_dir = f"C:/Users/timon/Projects/protein-structure-explorer/output/figures"
    pdb_id = "1crn"
    
    # Act
    es.plot_contact_map(contacts, pdb_id=pdb_id)
    
    # Assert
    assert os.path.exists(f"{output_dir}/{pdb_id}_contact_map.png")

def test_extract_atom_coordinates_chain_filter():
    
    """
    Test that extract_atom_coordinates correctly filters by chain_id.
    """
    
    # Arrange
    file_path = "C:/Users/timon/Projects/protein-structure-explorer/data/pdb/pdb4hhb.ent"
    structure_id = "4hhb"
    
    structure = es.load_pdb_structure(file_path, structure_id)
    
    # Act
    atom_df_chain_A = es.extract_atom_coordinates(structure, chain_id="A")
    
    # Assert
    assert type(atom_df_chain_A) == pd.DataFrame # Check that the returned object is a pandas DataFrame
    assert all(atom_df_chain_A.chain == "A")  # Check that all rows have chain_id "A"