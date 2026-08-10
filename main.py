import src.explore_structure as es

def create_contact_map(structure, structure_id, chain_id=None):
    atom_df = es.extract_atom_coordinates(structure, chain_id=chain_id)
    ca_df = es.get_ca_coordinates(atom_df)
    distance_matrix = es.calculate_distance_matrix(ca_df)
    contact_matrix = es.find_contacts(distance_matrix)
    es.plot_contact_map(contact_matrix=contact_matrix, pdb_id=structure_id, chain_id=chain_id)

def analyze_structure(structure_id, analyze_chains = False):
    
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
        
if __name__ == "__main__":
    analyze_structure("1crn")
    analyze_structure("4hhb")
    analyze_structure("4hhb", analyze_chains=True)
