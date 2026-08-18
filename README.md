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
* Identifies residue contacts using a configurable CA distance threshold.
* Generates and saves residue contact maps.
* Calculates contact statistics for each residue.
* Generates contact-count distributions.
* Generates contact-count-per-residue plots.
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
│   └── test_main.py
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
* Contact-map figures are saved in `output/figures/<PDB_ID>/contact_maps/`.
* Contact-distribution figures are saved in `output/figures/<PDB_ID>/contact_distributions/`.
* Contact-count figures are saved in `output/figures/<PDB_ID>/contact_counts/`.


## Requirements

* Python 3.14.0
* Biopython
* NumPy
* pandas
* Matplotlib
* pytest

All required packages are listed in `requirements.txt`.

To verify the Python version:

```bash
python --version
```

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

To use a custom contact-distance threshold:

```bash
python main.py 1crn --contact-threshold 6.0
```

The default threshold is 8.0 Å. A custom threshold must be positive.

The `--chains` and `--contact-threshold` options can also be combined.

```bash
python main.py 4hhb --chains --contact-threshold 6.0
```

The analysis pipeline:

1. Downloads the requested PDB structure.
2. Loads and parses the structure.
3. Generates a structure summary report.
4. Extracts alpha-carbon coordinates.
5. Calculates the pairwise CA distance matrix.
6. Identifies residue contacts using the contact-distance threshold.
7. Calculates contact statistics for each residue.
8. Generates a contact map.
9. Generates a contact-count distribution.
10. Generates a contact-count-per-residue plot.
11. Optionally repeats the contact analysis for each individual chain.

## Output

Structure summary reports are saved as text files in:

```text
output/reports/
```

Contact-analysis figures are organized by structure and figure type:

```text
output/figures/<PDB_ID>/
├── contact_maps/
├── contact_distributions/
└── contact_counts/
```

For example, analyzing `1crn` produces:

```text
output/
├── figures/
│   └── 1crn/
│       ├── contact_maps/
│       │   └── whole_structure.png
│       ├── contact_distributions/
│       │   └── whole_structure.png
│       └── contact_counts/
│           └── whole_structure.png
└── reports/
    └── 1crn_structure_summary.txt
```

When chain-specific analysis is enabled with `--chains`, additional figures are generated using the corresponding chain ID:

```text
output/
├── figures/
│   └── 4hhb/
│       ├── contact_maps/
│       │   ├── whole_structure.png
│       │   ├── chain_A.png
│       │   ├── chain_B.png
│       │   └── ...
│       ├── contact_distributions/
│       │   ├── whole_structure.png
│       │   ├── chain_A.png
│       │   ├── chain_B.png
│       │   └── ...
│       └── contact_counts/
│           ├── whole_structure.png
│           ├── chain_A.png
│           ├── chain_B.png
│           └── ...
└── reports/
    └── 4hhb_structure_summary.txt
```

## Testing

The project uses `pytest` for automated testing.

Run the complete test suite from the project root:

```bash
pytest
```

The tests cover structure loading, structure summaries, coordinate extraction, distance calculations, contact identification, contact statistics, report generation, contact-map plotting, contact-distribution plotting, contact-count plotting, and the main analysis workflow. Edge cases and command-line argument validation are also tested.

The test files are located under:

```text
tests/
├── test_explore_structure.py
└── test_main.py
```

## Version

### v1.1.0 — Contact Analysis and Visualization

This release expands the contact-analysis workflow with:

* configurable contact-distance thresholds via `--contact-threshold`
* optional chain-specific analysis via `--chains`
* contact statistics calculations
* contact-count-distribution plots
* contact-count-per-residue plots
* improved organization of generated figures
* expanded automated test coverage