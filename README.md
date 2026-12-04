# ATaRVa - a tandem repeat genotyper

[![Git](https://img.shields.io/badge/Git-F05032?logo=git&logoColor=white)](https://git-scm.com/)
[![Version](https://img.shields.io/github/v/release/dashnowlab/ATaRVa)](https://github.com/dashnowlab/ATaRVa/releases)

<p align=center>
  <img src="lib/ATaRVa_logo.png" alt="Logo of ATaRVa" width="200"/>
</p>

ATaRVa (pronounced uh-thur-va, IPA: /əθərvə/, Sanskrit: अथर्व) is a technology-agnostic tandem repeat genotyper, specially designed for long read data. The name expands to **A**nalysis of **Ta**ndem **R**epeat **Va**riation, and is derived from the Sanskrit word _Atharva_ meaning knowledge. ATaRVa is a collaborative effort between the [Sowpati Lab](https://genomics.ccmb.res.in/sowpatilab/) at CSIR-CCMB, India and [Dashnow Lab](http://dashnowlab.org/) at CU Anschutz, USA.


## Motivation
Long-read sequencing propelled comprehensive analysis of tandem repeats (TRs) in genomes. Current long-read TR genotypers are either platform specific or computationally inefficient. ATaRVa is designed to reuse read information across loci and skip large gaps in sparse repeat catalogs. ATaRVa also supports multiple worker processes, haplotyping, motif decomposition and methylation profiling, making it an invaluable tool for population scale TR analyses.

## Documentation

* [`genotype` usage](docs/genotype_usage.md): Inputs, options, examples, and an overview of VCF output fields.
* [`merge` usage](docs/merge_usage.md): Options and examples for merging ATaRVa VCF files.
* [Visualization](docs/visualization.md): Visualizing motif structure and methylation using VisuaMiTRa.
* [FAQs](docs/FAQs.md): Frequently asked questions about genotyping modes.
* [Changelog](docs/changelog.md): Changes across ATaRVa releases.

## Installation

### PyPI installation

ATaRVa can be directly installed using pip with the package name `ATaRVa`.

```bash
$ pip install ATaRVa
```
Alternatively, it can be installed from the source code:<br>
It is recommended to install this inside a Python virtual environment.

```bash
# Create a python env
$ python3 -m venv atarva_env

# Activate the env
$ source atarva_env/bin/activate
$ python -m pip install --upgrade pip

# Download the git repo
$ git clone https://github.com/SowpatiLab/ATaRVa.git

# Install
$ cd ATaRVa
$ python -m pip install .

# Deactivate the env
$ deactivate
```
Both of the methods add a console command `atarva`, which can be executed from any directory

Use Python **3.10–3.12**, matching the package's supported Python range.

The bundled Smith–Waterman libraries support glibc-based Linux on x86-64
and macOS 26 or later on Apple Silicon. The Docker image installs a native
Linux library and can also be built on ARM64.

### Docker installation
Build from the repository root, containing `Dockerfile`, `pyproject.toml`, and
`ATARVA/`. The image installs this local checkout and its dependencies using
Python 3.12. A host Python environment is not required.

```bash
docker info
docker build -t atarva .
docker run --rm atarva --help
docker run --rm atarva genotype --help
docker run --rm atarva merge --help
```

With a recent Buildx installation, you can check the build configuration
before building:

```bash
docker buildx version
docker buildx build --check .
```

### Building release artifacts

From a clean checkout, run these commands with Python 3.10–3.12 and the
`build` and `twine` packages installed. The platform tags match the bundled
native libraries.

```bash
python -m build --sdist
python -m build --wheel --config-setting=--build-option=--plat-name=manylinux_2_17_x86_64
python -m build --wheel --config-setting=--build-option=--plat-name=macosx_26_0_arm64
python -m twine check --strict dist/*
```

## Usage
The help message and available subcommands can be accessed using

```bash
$ atarva -h
#  or
$ atarva --help
```
which gives the following output

```
ATaRVa - Analysis of Tandem Repeat Variantion
Sowpati Lab & Dashnow Lab

Usage:
    atarva [OPTIONS] <COMMAND>

Commands:
  genotype  Tandem Repeat Genotyper
  merge     Merge ATaRVa VCF files

Options:
  -h, --help     Print help
  -v, --version  Print version
```

## Analysis script
All scripts used for analysis are provided in [ATaRVa_Manuscript](https://github.com/SowpatiLab/ATaRVa_Manuscript)

## Citation
If you find ATaRVa useful for your research, please cite it as follows:

ATaRVa: Analysis of Tandem Repeat Variation from Long Read Sequencing data  
_Abishek Kumar Sivakumar, Anukrati Sharma, Sriram Sudarsanam, Sai Siddharth Krishnavajjhala, Akshay Kumar Avvaru, Harriet Dashnow, Divya Tej Sowpati_<br>
_BioRxiv_, **doi:** https://doi.org/10.1101/2025.05.13.653434

## Contact
For queries or suggestions, please contact:

Divya Tej Sowpati - tej at csirccmb dot org <br>
Abishek Kumar S - abishekks at csirccmb dot org <br>
Harriet Dashnow - harriet dot dashnow at cuanschutz dot edu <br>
Akshay Kumar Avvaru - akshaykumar dot avvaru at cuanschutz dot edu
