import src.explore_structure as es
import argparse

def analyze_contacts(structure, 
                     structure_id, 
                     chain_id=None,
                     contact_threshold=8.0,
                     output_dir=es.FIGURES_DIR):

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
        The chain ID of the structure (default: None).
    contact_threshold: float, optional
        The distance threshold for considering a contact (default: 8.0 Å).

    Returns:
    --------
    None
    """

    atom_df = es.extract_atom_coordinates(structure, chain_id=chain_id)
    ca_df = es.get_ca_coordinates(atom_df)
    distance_matrix = es.calculate_distance_matrix(ca_df)
    contact_matrix = es.find_contacts(distance_matrix, threshold=contact_threshold)

    # plot contact map
    es.plot_contact_map(contact_matrix=contact_matrix, 
                        pdb_id=structure_id, 
                        chain_id=chain_id,
                        output_dir=output_dir)

    # plot contact distribution
    contact_statistics = es.calculate_contact_statistics(contact_matrix)
    es.plot_contact_distribution(contact_statistics, 
                                 pdb_id=structure_id, 
                                 chain_id=chain_id,
                                 output_dir=output_dir)
    
    # plot contacts per residue
    es.plot_contacts_per_residue(contact_statistics, 
                                 pdb_id=structure_id, 
                                 chain_id=chain_id,
                                 output_dir=output_dir)

    # CLI messages
    if chain_id is None:
        analysis_name = "WHOLE STRUCTURE"
    else:
        analysis_name = f"CHAIN {chain_id}"
        
    print(f"\t{analysis_name}:")
    print(f"\t\tContact map: {output_dir     / structure_id / 'contact_maps'}")
    print(f"\t\tContact distribution: {output_dir / structure_id / 'contact_distributions'}")
    print(f"\t\tContact counts: {output_dir / structure_id / 'contact_counts'}")
          
def analyze_structure(structure_id, 
                      analyze_chains = False,
                      contact_threshold=8.0,
                      output_dir=es.FIGURES_DIR):

    """
    Analyze a protein structure by downloading it, loading it, summarizing its information, generating a report, and creating contact maps.

    Parameters:
    -----------
    structure_id: str
        The PDB ID of the structure to analyze.
    analyze_chains: bool, optional
        Whether to analyze individual chains or the entire structure (default: False).
    contact_threshold: float, optional
        The distance threshold for considering a contact (default: 8.0 Å).

    Returns:
    --------
    None
    """
    
    # download and load structure
    file_path = es.download_pdb_structure(structure_id)
    structure = es.load_pdb_structure(file_path, structure_id)
    print(f"Structure '{structure_id}' downloaded and loaded successfully.")
    
    # report
    structure_summary = es.summarize_structure(structure)
    report_path = es.generate_report(structure_summary)
    print(f"Report generated at: {report_path}")
    
    # whole structure analysis
    print("\nStructure analysis:")
    analyze_contacts(structure, 
                     structure_id, 
                     contact_threshold=contact_threshold,
                     output_dir=output_dir)
    
    # chain-specific analysis (optional)
    if analyze_chains:
        for chain_id in structure_summary.chain_ids:
            analyze_contacts(structure, 
                             structure_id, 
                             chain_id=chain_id, 
                             contact_threshold=contact_threshold,
                             output_dir=output_dir)

def main():
    parser = argparse.ArgumentParser(
        description="Analyze a protein structure from its PDB ID")
    
    parser.add_argument("structure_id",
                        help="PDB ID of the protein structure to analyze, e.g. 1hhb")
    
    parser.add_argument("--chains",
                        action="store_true",
                        help="Generate contact maps for individual chains as well")

    parser.add_argument("--contact-threshold",
                        type=float,
                        default=8.0,
                        help="Distance threshold for considering a contact (default: 8.0 Å)")

    args = parser.parse_args()

    # check if contact threshold is valid
    if args.contact_threshold <= 0:
        parser.error("Contact threshold must be greater than 0")
    
    # run the analysis
    analyze_structure(structure_id=args.structure_id,
                      analyze_chains=args.chains,
                      contact_threshold=args.contact_threshold)
    
if __name__ == "__main__":
    main()

# # example: 1crn
# structure_id = "4hhb"
# pdb_id = "4hhb"
# # analyze_structure
# # download and load structure
# file_path = es.download_pdb_structure(structure_id)
# structure = es.load_pdb_structure(file_path, structure_id)

# # report
# structure_summary = es.summarize_structure(structure)
# report_path = es.generate_report(structure_summary)

# # create contact map
# atom_df = es.extract_atom_coordinates(structure)
# ca_df = es.get_ca_coordinates(atom_df)
# distance_matrix = es.calculate_distance_matrix(ca_df)
# contact_matrix = es.find_contacts(distance_matrix, threshold=8.0)
# es.plot_contact_map(contact_matrix=contact_matrix, 
#                                          pdb_id=structure_id)

# # contact statistics
# contact_statistics = es.calculate_contact_statistics(contact_matrix)
