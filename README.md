# Qubiter at GitHub

## Tutorial

The marimo notebook

* `qubiter/marimo_notebooks/Say_Hello_World_With_Qubiter.py`

is a good introduction to Qubiter's basic features. The other notebooks
in the `marimo_notebooks` folder discuss more advanced features. Each
notebook runs either interactively (`marimo edit <name>.py`) or as a
plain Python script (`python <name>.py`); `run_all_marimo.py` in that
folder runs them all.

The original Jupyter notebooks are kept in `qubiter/jupyter_notebooks/`
as a historical record, and can be read online via nbviewer:

* https://nbviewer.jupyter.org/github/artiste-qb-net/qubiter/tree/master/qubiter/jupyter_notebooks/

See also, at the readthedocs.org 
website, the beautiful documentation generated automatically by the Sphinx 
software based on Qubiter's docstrings and code:

* https://qubiter.readthedocs.io/en/latest/

## Installation

> **2026 note:** this repo has been ported to current Python (3.14+,
> numpy 2.x). See `PORTING_NOTES.md` for what changed. The recommended
> installation is a virtual environment plus an editable install:
> ```
> python3 -m venv .venv
> source .venv/bin/activate
> pip install -e .
> ```

## What is Qubiter?

The Qubiter project originally aimed to  provide eventually a full suite of tools, written mostly in Python, for designing and simulating quantum circuits on classical computers. By now it has been eclipsed by other more popular quantum computing frameworks. This is a maintenance port to Python 3.14. In addition the Jupyter Notebooks have been ported to Marimo. This port is preliminary meant to serve as an educational resource for gate based quantum computing as well as quantum compiler design. 


The earlier python version of Qubiter required a separate wrapper for using the LAPACK CSD (Cosine-Sine) CS Decompostion of Linear Algebra, as it was not included in scipy at the time. Meanwhile this functionality is now available in the standard package so this is what we used for this port.

The project included classes for reading and writing quantum circuit files. Also for expanding circuits with gates that have multiple controls into circuits with only CNOTs and single qubit rotation gates. Also for embedding a circuit inside a larger one. And, last but not least, it also includes a simulator.

The simulator hasn't been bench-marked and is not expected to be able to compete with other QC frameworks, but it should still be reasonably fast as it relies on Numpy.

Besides being amply documented with docstrings, each class has a main method at the end giving examples of its usage (and testing it). The project also includes a large collection of Jupyter notebooks, that we also ported to Marimo. We believe these are still a valuable resource for learning some physics and the basics of Quantum Computing.

The quantum circuits are saved as text files, which fasciltates easy exchange between QC environments, although you will have to write your own parser for this.

The quantum circuits are draw in ASCII (not in postscript or in a proprietary format). We believe that ASCII drawings of quantum circuits are surprisingly clear, expressive, and convenient, really all you need, plus, unlike other formats, they are super easy to edit. Using other formats might require you to master difficult subjects like postscript in order to write/edit circuit files. A totally unnecessary overhead!


## Original Contributors

(Alphabetical Order)
* Dekant, Henning
* Tregillus, Henry
* Tucci, Robert
* Yin, Tao
