# imports
import numpy as np
import matplotlib

matplotlib.use("Agg")

import main
import src.explore_structure as es

def test_analyze_contacts(tmp_path):

    """
    Test that analyze_contacts generates all expected plots and saves them correctly.
    """
    
    # Arrange
    file_path = es.PDB_DIR / "pdb1crn.ent"
    structure_id = "1crn"
    output_dir = tmp_path / "figures" 
    
    structure = es.load_pdb_structure(file_path, structure_id)
    
    # Act
    main.analyze_contacts(structure, 
                        structure_id=structure_id, 
                        contact_threshold=8.0,
                        output_dir=output_dir)

    # Assert
    assert (output_dir / structure_id / "contact_maps" / "whole_structure.png").exists()
    assert (output_dir / structure_id / "contact_distributions" / "whole_structure.png").exists()
    assert (output_dir / structure_id / "contact_counts" / "whole_structure.png").exists()  