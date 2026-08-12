# Protein Structure Explorer

Protein Structure Explorer is a Python-based tool for exploring and analyzing protein structures from PDB files. It provides a simple workflow for downloading structures from the RCSB PDB database, extracting structural information, identifying residue contacts, and generating contact-map visualizations and summary reports.

## Features

* Downloads PDB structures from the RCSB PDB database.
* Parses and summarizes protein structures, including:

  * number of models and protein chains
  * residue and atom counts
  * amino-acid sequences
  * residue composition
  * chain-specific information
* Extracts atom and alpha-carbon (CA) coordinates.
* Calculates pairwise CA distance matrices.
* Identifies residue contacts using a configurable distance threshold.
* Generates and saves residue contact maps.
* Generates text-based structure summary reports.
* Supports analysis of individual protein chains.
* Provides a command-line interface for analyzing structures by PDB ID.
* Includes automated tests for the main functionality.

## Project Structure

```text
protein-structure-explorer/
├── data/
│   └── pdb/
│       ├── pdb1crn.ent
│       └── pdb4hhb.ent
├── src/
│   ├── __init__.py
│   └── explore_structure.py
├── tests/
│   └── test_explore_structure.py
├── .gitignore
├── README.md
├── main.py
├── pytest.ini
└── requirements.txt
```

The `data/pdb/` directory contains example PDB structures used for testing and demonstration:

* `pdb1crn.ent` — example single-chain protein structure.
* `pdb4hhb.ent` — example multi-chain protein structure used to demonstrate chain-specific analysis.

The `src/` directory contains the project's structure-analysis code. The `__init__.py` file marks `src` as a Python package, while `explore_structure.py` contains the main structure parsing, analysis, reporting, and visualization functions.

The `tests/` directory contains the automated tests for the project's core functionality.

Analysis results are generated in the `output/` directory:

* Structure summary reports are saved in `output/reports/`.
* Contact-map figures are saved in `output/figures/<PDB_ID>/`.


## Requirements

* Python 3.14.0
* Biopython
* NumPy
* pandas
* Matplotlib
* pytest

All required packages can be installed using `requirements.txt`.

## Installation

Clone the repository and navigate into the project directory:

```bash
git clone https://github.com/Timonke27/protein-structure-explorer.git
cd protein-structure-explorer
```

Create and activate a virtual environment:

```bash
python -m venv .venv
```

On Windows:

```bash
.venv\Scripts\activate
```

On macOS/Linux:

```bash
source .venv/bin/activate
```

Install the required dependencies:

```bash
pip install -r requirements.txt
```

## Usage

Protein structures can be analyzed by providing their PDB ID as a command-line argument.

For example:

```bash
python main.py 1crn
```

To analyze the individual chains of a structure as well:

```bash
python main.py 4hhb --chains
```

The analysis pipeline:

1. Downloads the requested PDB structure.
2. Loads and parses the structure.
3. Generates a structure summary report.
4. Extracts alpha-carbon coordinates.
5. Calculates the pairwise CA distance matrix.
6. Identifies residue contacts using the contact-distance threshold.
7. Generates a contact map for the complete structure.
8. Optionally generates contact maps for each individual chain.

## Output

Structure summary reports are saved as text files in:

```text
output/reports/
```

Contact maps are saved as PNG files in:

```text
output/figures/<PDB_ID>/
```

For example:

```text
output/
├── figures/
│   └── 1crn/
│       └── structure_contact_map.png
└── reports/
    └── 1crn_structure_summary.txt
```

When chain-specific analysis is enabled, additional contact maps are generated for each chain.

## Testing

The project uses `pytest` for automated testing.

Run the complete test suite from the project root:

```bash
pytest
```

The tests cover the main structure-loading, structure-summary, coordinate-extraction, distance-calculation, contact-identification, report-generation, and contact-map functionality.

## Version

### v1.0.0 — Initial Stable Release

This release represents the first stable version of Protein Structure Explorer and establishes the core structure-analysis workflow for future development.

> **Note:** This is the initial stable release (v1.0.0). Future releases may expand the structural analysis and visualization capabilities.

```
```
