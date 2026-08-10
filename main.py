import src.explore_structure as es
import argparse

def create_contact_map(structure, structure_id, chain_id=None):

    """
    Create a contact map for the given structure and chain (if specified).
    The contact map is generated based on the distances between CA atoms of the residues in the structure.

    Parameters:
    -----------
    structure: Bio.PDB.Structure.Structure
        The PDB structure for which to create the contact map.
    structure_id: str
        The PDB ID of the structure.
    chain_id: str, optional
        The chain ID of the structure (default is None).

    Returns:
    --------
    None
    """

    atom_df = es.extract_atom_coordinates(structure, chain_id=chain_id)
    ca_df = es.get_ca_coordinates(atom_df)
    distance_matrix = es.calculate_distance_matrix(ca_df)
    contact_matrix = es.find_contacts(distance_matrix)
    es.plot_contact_map(contact_matrix=contact_matrix, 
                                             pdb_id=structure_id, 
                                             chain_id=chain_id)

def analyze_structure(structure_id, analyze_chains = False):

    """
    Analyze a protein structure by downloading it, loading it, summarizing its information, generating a report, and creating contact maps.

    Parameters:
    -----------
    structure_id: str
        The PDB ID of the structure to analyze.
    analyze_chains: bool, optional
        Whether to analyze individual chains or the entire structure (default is False).

    Returns:
    --------
    None
    """
    
    # download and load structure
    file_path = es.download_pdb_structure(structure_id)
    structure = es.load_pdb_structure(file_path, structure_id)
    
    # report
    structure_summary = es.summarize_structure(structure)
    report_path = es.generate_report(structure_summary)
    
    # whole structure contact map
    create_contact_map(structure, structure_id)
    
    # chain-specific contact maps (optional)
    if analyze_chains:
        for chain_id in structure_summary.chain_ids:
            create_contact_map(structure, structure_id, chain_id=chain_id)
        
def main():
    parser = argparse.ArgumentParser(
        description="Analyze a protein structure from its PDB ID"
        )
    parser.add_argument("structure_id",
                        help="PDB ID of the protein structure to analyze, e.g. 1hhb")
    
    parser.add_argument("--chains",
                        action="store_true",
                        help="Generate contact maps for individual chains as well"
                        )
    
    args = parser.parse_args()
    
    analyze_structure(structure_id=args.structure_id.lower(),
                      analyze_chains=args.chains)
    
if __name__ == "__main__":
    main()
